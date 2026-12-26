#!/usr/bin/env python3
"""Prepare compact, auditable input datasets in submission/PC-002004/data/ from downloaded sources."""
import csv
import os
import re
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TMP = ROOT / ".tmp" / "PC-002004"
OUT = Path(__file__).resolve().parent / "data"
OUT.mkdir(parents=True, exist_ok=True)


def parse_time_s(val_s: str, unit: str):
    if not val_s or val_s in ("?", "*", "stbl", "p-unst"):
        return None, None, False
    est = "#" in val_s
    s = val_s.replace("#", "").replace("~", "").replace(">", "").replace("<", "").strip()
    try:
        v = float(s)
    except ValueError:
        return None, None, est
    scale = {
        "ys": 1e-24, "zs": 1e-21, "as": 1e-18, "fs": 1e-15, "ps": 1e-12,
        "ns": 1e-9, "us": 1e-6, "ms": 1e-3, "s": 1.0,
        "m": 60.0, "h": 3600.0, "d": 86400.0, "y": 31557600.0,
        "ky": 3.15576e10, "My": 3.15576e13, "Gy": 3.15576e16,
    }.get(unit.strip())
    if scale is None:
        return None, None, est
    return v * scale, scale, est


def parse_bplus_mode(decay_str: str):
    """Parse B+ or EC branching fraction (percent -> fraction [0,1]) from NUBASE decay string.
    Returns (kind, val, unc, raw_token) where kind in {'meas','approx','ul','ll','obs','none'}.
    Note: NUBASE reports total weak (EC+beta+) as B+ when not separated, or EC specifically."""
    if not decay_str:
        return "none", None, None, ""
    tokens = [t.strip() for t in decay_str.split(";") if t.strip()]
    # Match exact B+ or EC (avoid B+SF, B+p, etc.)
    best = None
    for tok in tokens:
        if re.match(r"^(B\+|EC)(SF|p|a|n|A)", tok):
            continue
        m = re.match(r"^(B\+|EC)\s*(=|~|<|>|\?)\s*([0-9.]+)?(?:\s+([0-9.]+))?", tok)
        if m:
            label, op, num_s, unc_s = m.groups()
            if op == "?":
                cand = ("obs", None, None, tok)
            elif num_s is None:
                cand = ("obs", None, None, tok)
            else:
                val = float(num_s) / 100.0
                # NUBASE uncertainty is in last digits of num_s (e.g., "30 11" -> 0.30 +/- 0.11; "0.06 2" -> 0.0006 +/- 0.0002; "84.8 26" -> 0.848 +/- 0.026)
                unc = None
                if unc_s is not None:
                    if "." in num_s:
                        ndec = len(num_s.split(".")[1])
                        unc = float(unc_s) * (10.0 ** (-ndec)) / 100.0
                    else:
                        unc = float(unc_s) / 100.0
                kind = {"=": "meas", "~": "approx", "<": "ul", ">": "ll"}[op]
                cand = (kind, val, unc, tok)
            # Prefer measured/ul over '?'
            if best is None or (best[0] == "obs" and cand[0] != "obs"):
                best = cand
        elif re.match(r"^(B\+|EC)\s*\?$", tok):
            if best is None:
                best = ("obs", None, None, tok)
    return best if best is not None else ("none", None, None, "")


def parse_ame(fn: Path):
    out = {}
    for line in open(fn, encoding="utf-8", errors="ignore"):
        if len(line) < 100:
            continue
        try:
            Z = int(line[11:14])
            A = int(line[16:19])
        except ValueError:
            continue
        if not (99 <= Z <= 119):
            continue
        me_s = line[29:42].strip()
        dme_s = line[42:54].strip()
        if not me_s or me_s == "*":
            continue
        est = "#" in me_s
        try:
            me = float(me_s.replace("#", ""))
            dme = float(dme_s.replace("#", ""))
        except ValueError:
            continue
        out[(Z, A)] = (me, dme, est)
    return out


def parse_nubase(fn: Path):
    out = {}
    for line in open(fn, encoding="utf-8", errors="ignore"):
        if line.startswith("#") or len(line) < 115:
            continue
        try:
            A = int(line[0:3])
            zzzi = line[4:8]
            Z = int(zzzi[:3])
            iso = int(zzzi[3])
        except ValueError:
            continue
        if not (101 <= Z <= 118):
            continue
        name = line[11:16].strip()
        ex_s = line[42:54].strip() if len(line) >= 54 else ""
        hl_s = line[69:78].strip()
        unit = line[78:80].strip()
        hl_unc_s = line[81:88].strip()
        jpi = line[88:102].strip()
        decay = line[119:].strip() if len(line) > 119 else ""
        t_s, scale, t_est = parse_time_s(hl_s, unit)
        dt_s = None
        if scale is not None and hl_unc_s:
            try:
                dt_s = float(hl_unc_s.replace("#", "")) * scale
            except ValueError:
                dt_s = None
        lim_flag = ""
        if hl_s.startswith(">"):
            lim_flag = ">"
        elif hl_s.startswith("<"):
            lim_flag = "<"
        elif hl_s.startswith("~"):
            lim_flag = "~"
        bk, bv, bu, btok = parse_bplus_mode(decay)
        out[(Z, A, iso)] = {
            "Z": Z, "A": A, "iso": iso, "name": name, "Ex_keV": ex_s,
            "T_half_raw": f"{hl_s} {unit}".strip(), "T_half_s": t_s, "dT_half_s": dt_s,
            "T_est": t_est, "T_flag": lim_flag, "Jpi": jpi,
            "decay_str": decay, "bplus_kind": bk, "bplus_val": bv, "bplus_unc": bu, "bplus_tok": btok,
        }
    return out


def main():
    # 1. Copy verbatim EC_SHE data files
    shutil.copy2(TMP / "EC_SHE" / "data_DDPC1" / "results_EC.txt", OUT / "ec_she_ddpc1.txt")
    shutil.copy2(TMP / "EC_SHE" / "data_DDPCX" / "results_EC.txt", OUT / "ec_she_ddpcx.txt")
    shutil.copy2(TMP / "EC_SHE" / "supplemental_material" / "results_No_stat_unc_0218.txt", OUT / "ravlic_no_stat_unc.txt")
    shutil.copy2(TMP / "electron_capture_exact" / "density_radial.dat", OUT / "og294_dft_density_radial.dat")

    # Record git commit hashes
    hashes = {}
    for repo in ("EC_SHE", "electron_capture_exact"):
        h = subprocess.check_output(["git", "-C", str(TMP / repo), "rev-parse", "HEAD"], text=True).strip()
        hashes[repo] = h
    (OUT / "source_commits.txt").write_text("\n".join(f"{k}: {v}" for k, v in hashes.items()) + "\n")

    # 2. Parse Table S2 from 2409.04620 SM-final.tex
    sm_path = ROOT / ".tmp" / "triage_weakkn" / "SM-final.tex"
    sm_txt = sm_path.read_text()
    m_tab = re.search(r"\\label\{betam-table\}(.*?)\\end\{table\}", sm_txt, flags=re.S)
    assert m_tab, "Table S2 not found in SM-final.tex"
    s2_rows = []
    # Match pairs: 104 & ${}^{255}$Rf & $ 0.11 \pm 0.04 $
    pat = re.compile(r"(\d{3})\s*&\s*\$\{\}\^\{(\d{3})\}\$([A-Za-z]{2})\s*&\s*\$\s*([0-9.]+)\s*\\pm\s*([0-9.]+)\s*\$")
    for Z_s, A_s, el, r_s, dr_s in pat.findall(m_tab.group(1)):
        s2_rows.append({"Z": int(Z_s), "A": int(A_s), "el": el, "nucl": f"{el}{A_s}",
                        "R_SM": float(r_s), "dR_SM": float(dr_s)})
    assert len(s2_rows) == 44, f"Expected 44 Table S2 rows, got {len(s2_rows)}"
    with open(OUT / "ravlic_table_s2.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["Z", "A", "el", "nucl", "R_SM", "dR_SM"])
        w.writeheader(); w.writerows(s2_rows)

    # 3. Extract Og282-Og300 and Fe50/Pd96/Dy150 benchmark data from electron_capture_exact
    ec_ex = TMP / "electron_capture_exact"
    def read_res(p: Path):
        ls = p.read_text().splitlines()
        hl = float(ls[0].strip())
        lam = float(ls[1].strip())
        orbs = {}
        for l in ls[3:]:
            parts = l.split()
            if len(parts) >= 3:
                orbs[parts[0]] = (float(parts[1]), float(parts[2]), float(parts[3]) if len(parts) >= 4 else None)
        return hl, lam, orbs

    bench_rows = []
    for tree in ("calculations_R", "calculations_DFT"):
        for A in range(282, 302, 2):
            for mode in ("FF_1m", "GT_1p"):
                if tree == "calculations_DFT" and mode == "GT_1p":
                    continue
                if not (ec_ex / tree / f"Og{A}" / mode / "K0").exists():
                    continue
                vals = {}
                for kind in ("LO", "dirac", "mcdf"):
                    _, l0, _ = read_res(ec_ex / tree / f"Og{A}" / mode / "K0" / f"results_{kind}.out")
                    _, l1, _ = read_res(ec_ex / tree / f"Og{A}" / mode / "K1" / f"results_{kind}.out")
                    # K1 already includes the 2-fold (+1,-1) degeneracy factor (confirmed by spherical Pd96 K1/K0=1.9987 and figures.ipynb cell 7)
                    vals[kind] = (l0, l1, l0 + l1)
                bench_rows.append({
                    "tree": tree, "nucl": f"Og{A}", "Z": 118, "A": A, "mode": mode,
                    "lam_LO_K0": vals["LO"][0], "lam_LO_K1": vals["LO"][1], "lam_LO_tot": vals["LO"][2],
                    "lam_D_K0": vals["dirac"][0], "lam_D_K1": vals["dirac"][1], "lam_D_tot": vals["dirac"][2],
                    "lam_M_K0": vals["mcdf"][0], "lam_M_K1": vals["mcdf"][1], "lam_M_tot": vals["mcdf"][2],
                    "ratio_D_LO": vals["dirac"][2] / vals["LO"][2],
                    "ratio_M_LO": vals["mcdf"][2] / vals["LO"][2],
                    "ratio_M_D": vals["mcdf"][2] / vals["dirac"][2],
                })
    for nuc, Z, A in [("Fe50", 26, 50), ("Pd96", 46, 96), ("Dy150", 66, 150)]:
        vals = {}
        for kind in ("LO", "dirac", "mcdf"):
            _, l0, _ = read_res(ec_ex / "calculations_R" / nuc / "GT_1p" / "K0" / f"results_{kind}.out")
            _, l1, _ = read_res(ec_ex / "calculations_R" / nuc / "GT_1p" / "K1" / f"results_{kind}.out")
            vals[kind] = (l0, l1, l0 + l1)
        bench_rows.append({
            "tree": "calculations_R", "nucl": nuc, "Z": Z, "A": A, "mode": "GT_1p",
            "lam_LO_K0": vals["LO"][0], "lam_LO_K1": vals["LO"][1], "lam_LO_tot": vals["LO"][2],
            "lam_D_K0": vals["dirac"][0], "lam_D_K1": vals["dirac"][1], "lam_D_tot": vals["dirac"][2],
            "lam_M_K0": vals["mcdf"][0], "lam_M_K1": vals["mcdf"][1], "lam_M_tot": vals["mcdf"][2],
            "ratio_D_LO": vals["dirac"][2] / vals["LO"][2],
            "ratio_M_LO": vals["mcdf"][2] / vals["LO"][2],
            "ratio_M_D": vals["mcdf"][2] / vals["dirac"][2],
        })
    with open(OUT / "ravlic_exact_benchmarks.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(bench_rows[0].keys()))
        w.writeheader(); w.writerows(bench_rows)

    # Save Og294 FF_1m K0 partial orbital table from calculations_R
    orb_rows = []
    _, _, lo_o = read_res(ec_ex / "calculations_R" / "Og294" / "FF_1m" / "K0" / "results_LO.out")
    _, _, di_o = read_res(ec_ex / "calculations_R" / "Og294" / "FF_1m" / "K0" / "results_dirac.out")
    _, _, mc_o = read_res(ec_ex / "calculations_R" / "Og294" / "FF_1m" / "K0" / "results_mcdf.out")
    for lbl in lo_o:
        orb_rows.append({
            "orb": lbl,
            "E_LO_MeV": lo_o[lbl][0], "lam_LO": lo_o[lbl][1], "beta_LO": lo_o[lbl][2],
            "E_D_MeV": di_o[lbl][0], "lam_D": di_o[lbl][1],
            "E_M_MeV": mc_o[lbl][0], "lam_M": mc_o[lbl][1],
        })
    with open(OUT / "ravlic_og294_orbitals.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(orb_rows[0].keys()))
        w.writeheader(); w.writerows(orb_rows)

    # Save Og294 FF_1m K0 DIRAC/MCDF wave functions at key nuclear radii (compact, <10 KB!)
    import numpy as np
    wf_rows = []
    for lbl in ("1s1_2", "2s1_2", "3s1_2", "4s1_2", "1p1_2", "2p1_2", "3p1_2"):
        d_rad = np.loadtxt(ec_ex / "calculations_R" / "Og294" / "FF_1m" / "K0" / f"WAVES_INT_{lbl}_DIRAC.DAT")
        d_mcdf = np.loadtxt(ec_ex / "calculations_R" / "Og294" / "FF_1m" / "K0" / f"WAVES_INT_{lbl}_MCDF.DAT")
        d_rad = d_rad[d_rad[:, 0].argsort()]; d_mcdf = d_mcdf[d_mcdf[:, 0].argsort()]
        for r_target in (0.395, 3.56, 6.41, 8.20):
            ir = int(np.argmin(np.abs(d_rad[:, 0] - r_target)))
            im = int(np.argmin(np.abs(d_mcdf[:, 0] - r_target)))
            wf_rows.append({
                "orb": lbl, "r_fm": float(d_rad[ir, 0]),
                "G_DIRAC": float(d_rad[ir, 1]), "F_DIRAC": float(d_rad[ir, 2]),
                "G_MCDF": float(d_mcdf[im, 1]), "F_MCDF": float(d_mcdf[im, 2]),
            })
    with open(OUT / "ravlic_og294_wf_samples.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(wf_rows[0].keys()))
        w.writeheader(); w.writerows(wf_rows)

    # Also save DFT vs R 1s1_2 comparison at 0.395 fm for audit transparency
    d1r = np.loadtxt(ec_ex / "calculations_R" / "Og294" / "FF_1m" / "K0" / "WAVES_INT_1s1_2_DIRAC.DAT")
    d2r = np.loadtxt(ec_ex / "calculations_R" / "Og294" / "FF_1m" / "K0" / "WAVES_INT_1s1_2_MCDF.DAT")
    d1d = np.loadtxt(ec_ex / "calculations_DFT" / "Og294" / "FF_1m" / "K0" / "WAVES_INT_1s1_2_DIRAC.DAT")
    d2d = np.loadtxt(ec_ex / "calculations_DFT" / "Og294" / "FF_1m" / "K0" / "WAVES_INT_1s1_2_MCDF.DAT")
    for arr in (d1r, d2r, d1d, d2d):
        arr[:] = arr[arr[:, 0].argsort()]
    ir = int(np.argmin(np.abs(d1r[:, 0] - 0.395)))
    with open(OUT / "ravlic_dft_vs_r_audit.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["tree", "r_fm", "G_DIRAC", "G_MCDF", "MCDF_over_DIRAC", "sq_ratio"])
        w.writerow(["calculations_R", float(d1r[ir, 0]), float(d1r[ir, 1]), float(d2r[ir, 1]),
                    float(d2r[ir, 1] / d1r[ir, 1]), float((d2r[ir, 1] / d1r[ir, 1]) ** 2)])
        w.writerow(["calculations_DFT", float(d1d[ir, 0]), float(d1d[ir, 1]), float(d2d[ir, 1]),
                    float(d2d[ir, 1] / d1d[ir, 1]), float((d2d[ir, 1] / d1d[ir, 1]) ** 2)])

    # 4. Parse AME2020, AME2026, NUBASE2020, NUBASE2026 for Z=101-118
    a20 = parse_ame(TMP / "mass_1.mas20.txt")
    a26 = parse_ame(TMP / "mass.mas26.txt")
    n20 = parse_nubase(TMP / "nubase_4.mas20.txt")
    n26 = parse_nubase(TMP / "nubase.mas26.txt")

    def qec(ame, Z, A):
        if (Z, A) in ame and (Z - 1, A) in ame:
            me_p, d_p, e_p = ame[(Z, A)]
            me_d, d_d, e_d = ame[(Z - 1, A)]
            return (me_p - me_d) / 1000.0, (d_p ** 2 + d_d ** 2) ** 0.5 / 1000.0, (e_p or e_d)
        return None, None, None

    merged = []
    for key in sorted(set(n20) | set(n26)):
        Z, A, iso = key
        r20 = n20.get(key, {})
        r26 = n26.get(key, {})
        q20, dq20, qe20 = qec(a20, Z, A)
        q26, dq26, qe26 = qec(a26, Z, A)
        merged.append({
            "Z": Z, "A": A, "iso": iso,
            "name": r26.get("name") or r20.get("name"),
            "Ex_keV": r26.get("Ex_keV") or r20.get("Ex_keV", ""),
            "QEC_20_MeV": q20, "dQEC_20_MeV": dq20, "QEC_20_est": qe20,
            "QEC_26_MeV": q26, "dQEC_26_MeV": dq26, "QEC_26_est": qe26,
            "T20_s": r20.get("T_half_s"), "dT20_s": r20.get("dT_half_s"), "T20_flag": r20.get("T_flag", ""), "T20_est": r20.get("T_est", ""), "T20_raw": r20.get("T_half_raw", ""),
            "Jpi20": r20.get("Jpi", ""), "decay20": r20.get("decay_str", ""),
            "bp20_kind": r20.get("bplus_kind", "none"), "bp20_val": r20.get("bplus_val"), "bp20_unc": r20.get("bplus_unc"), "bp20_tok": r20.get("bplus_tok", ""),
            "T26_s": r26.get("T_half_s"), "dT26_s": r26.get("dT_half_s"), "T26_flag": r26.get("T_flag", ""), "T26_est": r26.get("T_est", ""), "T26_raw": r26.get("T_half_raw", ""),
            "Jpi26": r26.get("Jpi", ""), "decay26": r26.get("decay_str", ""),
            "bp26_kind": r26.get("bplus_kind", "none"), "bp26_val": r26.get("bplus_val"), "bp26_unc": r26.get("bplus_unc"), "bp26_tok": r26.get("bplus_tok", ""),
        })
    with open(OUT / "ame_nubase_z101_118.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(merged[0].keys()))
        w.writeheader(); w.writerows(merged)

    print(f"Prepared data in {OUT}:")
    for p in sorted(OUT.iterdir()):
        print(f"  {p.name:35s} {p.stat().st_size:8d} B")
    print(f"Counts: Table S2={len(s2_rows)}, benchmarks={len(bench_rows)}, AME/NUBASE rows={len(merged)}")


if __name__ == "__main__":
    main()
