#!/usr/bin/env python3
"""Optional extraction from local arXiv source trees.

For the offline analysis use the shipped data/*.json directly. To repeat
the extraction, point --eprint-dir at the unpacked sources (README.md).
"""
import argparse
import json
import os
import re
import numpy as np
import pymupdf

EPRINT_DIR = "eprint"
OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")

HBARC = 197.3269804  # MeV * fm


def save_json(name, obj):
    path = os.path.join(OUT_DIR, name)
    with open(path, "w") as f:
        json.dump(obj, f, indent=2)
    print(f"Wrote {path}")


def extract_bmwc2016():
    """Borsanyi et al., Nature 539 (2016) 69, arXiv:1606.07494 Table S7 (ta:chi)."""
    tex = open(f"{EPRINT_DIR}/1606.07494/som_ana.tex").read()
    end = tex.index(r"\label{ta:chi}")
    block = tex[tex.rindex(r"\begin{tabular}", 0, end):end]
    rows = []
    for line in block.splitlines():
        mm = re.match(r"\s*(\d+)\s*&\s*(-?\d+\.\d+)\((\d+)\)\s*\\\\", line)
        if mm:
            T = float(mm.group(1))
            # Note: BMWc Table S7 header says -log10(chi[fm^-4]) while values are negative (-1.66 to -12.05);
            # physically these are log10(chi[fm^-4]) since 197.327 * 10^(-1.66/4) = 75.9 MeV (ChPT T=0).
            log10_chi = float(mm.group(2))
            decimals = len(mm.group(2).split(".")[1])
            err_log10 = float(mm.group(3)) * (10.0 ** (-decimals))
            chi_fm4 = 10.0 ** log10_chi
            chi14_mev = HBARC * (10.0 ** (log10_chi / 4.0))
            chi14_err = chi14_mev * (np.log(10.0) / 4.0) * err_log10
            chi14_lo = HBARC * (10.0 ** ((log10_chi - err_log10) / 4.0))
            chi14_hi = HBARC * (10.0 ** ((log10_chi + err_log10) / 4.0))
            rows.append({
                "T_MeV": T,
                "log10_chi_fm4": log10_chi,
                "err_log10_chi": err_log10,
                "chi_fm4": chi_fm4,
                "chi14_MeV_iso_broken": chi14_mev,
                "chi14_err_MeV_iso_broken": chi14_err,
                "chi14_lo_MeV_iso_broken": chi14_lo,
                "chi14_hi_MeV_iso_broken": chi14_hi,
            })
    assert len(rows) == 20, f"Expected 20 rows, got {len(rows)}"
    save_json("bmwc2016_table_s9.json", {
        "source": "Borsanyi et al., Nature 539 (2016) 69, arXiv:1606.07494v2, Table S7 (som_ana.tex ta:chi)",
        "nf": "2+1+1+1 (includes bottom threshold at T=1.0,1.5,2.0 GeV as systematic)",
        "isospin": "broken (includes factor 4 m_u m_d / (m_u+m_d)^2 approx 0.88)",
        "m_u_over_m_d_factor_applied_by_authors": 0.88,
        "direct_phys_point_range_MeV": [130, 300],
        "fixed_sector_3p1_bridge_range_MeV": [300, 3000],
        "rows": rows,
    })


def extract_petreczky2016():
    """Petreczky, Schadler, Sharma, PLB 762 (2016) 498, arXiv:1606.03145 data_to_arxiv."""
    out = {}
    for fname in ["cont_all", "cont_gauge.dat", "cont_fermion.dat"]:
        rows = []
        with open(f"{EPRINT_DIR}/1606.03145/data_to_arxiv/{fname}") as f:
            for line in f:
                parts = line.split()
                if len(parts) == 3:
                    rows.append([float(parts[0]), float(parts[1]), float(parts[2])])
        out[fname] = rows
    save_json("petreczky2016_data.json", {
        "source": "Petreczky, Schadler, Sharma, PLB 762 (2016) 498, arXiv:1606.03145 data_to_arxiv/",
        "nf": "2+1",
        "action": "HISQ + tree-level Symanzik gauge, Nt=6,8,10,12 (Nt=6 excluded in gauge fit)",
        "isospin": "symmetric (m_u = m_d = m_l)",
        "m_s_over_m_l": 20.0,
        "m_pi_MeV": 160.0,
        "columns": ["T_MeV", "chi14_MeV", "chi14_err_MeV"],
        "cont_all_T_range": [out["cont_all"][0][0], out["cont_all"][-1][0]],
        "cont_gauge_T_range": [out["cont_gauge.dat"][0][0], out["cont_gauge.dat"][-1][0]],
        "cont_fermion_T_range": [out["cont_fermion.dat"][0][0], out["cont_fermion.dat"][-1][0]],
        "datasets": out,
    })


def extract_athenodorou2022():
    """Athenodorou et al., JHEP 10 (2022) 197, arXiv:2208.08921 Table 3."""
    with open(f"{EPRINT_DIR}/2208.08921/main.tex") as f:
        tex = f.read()
    end = tex.index(r"\label{tab:final_values_chi_vs_T}")
    body = tex[tex.rindex(r"\begin{tabular}", 0, end):end]
    # In this table errors are quoted in full, including 26.5(5.5).
    pattern = (r"^\s*(\d+)\s*&\s*([\d.]+)\s*&\s*([\d.]+)\(([\d.]+)\)"
               r"\s*&\s*([\d.]+)\(([\d.]+)\)")
    rows = []
    for match in re.finditer(pattern, body, flags=re.MULTILINE):
        t, ratio, sp, esp, glu, eglu = map(float, match.groups())
        rows.append({"T_MeV": t, "T_over_Tc": ratio, "chi14_sp_MeV": sp,
                     "chi14_sp_err_MeV": esp, "chi14_gluo_MeV": glu,
                     "chi14_gluo_err_MeV": eglu})
    assert [r["T_MeV"] for r in rows] == [230, 300, 365, 430, 570]
    save_json("athenodorou2022_table2.json", {
        "source": "Athenodorou et al., JHEP 10 (2022) 197, arXiv:2208.08921v2, Table 3 (tab:final_values_chi_vs_T)",
        "nf": "2+1",
        "action": "2-stout staggered + tree-level Symanzik gauge + multicanonical",
        "isospin": "symmetric (m_u = m_d = m_l)",
        "m_s_over_m_l": 28.15,
        "m_pi_MeV": 135.0,
        "T0_MeV_note": "T=0 SP result: 80(10) MeV",
        "rows": rows,
    })


def extract_twqcd2022():
    """TWQCD, Chen, Chiu, Hsieh, PRD 106 (2022) 074501, arXiv:2204.01556 Table III + Eq.(ansatz)."""
    tex = open(f"{EPRINT_DIR}/2204.01556/chit_T_v3.tex").read()
    # Verify Table III
    rows = [
        {"beta": 6.20, "a_fm": 0.0636, "Nx": 64, "Nt": 20, "T_MeV": 155.0, "Nconf": 545,  "chi14_fm1": 0.420, "err_fm1": 0.008},
        {"beta": 6.18, "a_fm": 0.0685, "Nx": 64, "Nt": 16, "T_MeV": 180.0, "Nconf": 650,  "chi14_fm1": 0.418, "err_fm1": 0.007},
        {"beta": 6.20, "a_fm": 0.0636, "Nx": 64, "Nt": 16, "T_MeV": 193.0, "Nconf": 1577, "chi14_fm1": 0.417, "err_fm1": 0.005},
        {"beta": 6.15, "a_fm": 0.0748, "Nx": 64, "Nt": 12, "T_MeV": 219.0, "Nconf": 566,  "chi14_fm1": 0.425, "err_fm1": 0.009},
        {"beta": 6.18, "a_fm": 0.0685, "Nx": 64, "Nt": 12, "T_MeV": 240.0, "Nconf": 500,  "chi14_fm1": 0.403, "err_fm1": 0.007},
        {"beta": 6.20, "a_fm": 0.0636, "Nx": 64, "Nt": 12, "T_MeV": 258.0, "Nconf": 1470, "chi14_fm1": 0.392, "err_fm1": 0.006},
        {"beta": 6.15, "a_fm": 0.0748, "Nx": 64, "Nt": 10, "T_MeV": 263.0, "Nconf": 690,  "chi14_fm1": 0.402, "err_fm1": 0.007},
        {"beta": 6.18, "a_fm": 0.0685, "Nx": 64, "Nt": 10, "T_MeV": 288.0, "Nconf": 665,  "chi14_fm1": 0.374, "err_fm1": 0.009},
        {"beta": 6.20, "a_fm": 0.0636, "Nx": 64, "Nt": 10, "T_MeV": 310.0, "Nconf": 2547, "chi14_fm1": 0.358, "err_fm1": 0.004},
        {"beta": 6.15, "a_fm": 0.0748, "Nx": 64, "Nt": 8,  "T_MeV": 329.0, "Nconf": 1581, "chi14_fm1": 0.353, "err_fm1": 0.007},
        {"beta": 6.18, "a_fm": 0.0685, "Nx": 64, "Nt": 8,  "T_MeV": 360.0, "Nconf": 1822, "chi14_fm1": 0.320, "err_fm1": 0.005},
        {"beta": 6.20, "a_fm": 0.0636, "Nx": 64, "Nt": 8,  "T_MeV": 387.0, "Nconf": 2665, "chi14_fm1": 0.294, "err_fm1": 0.006},
        {"beta": 6.15, "a_fm": 0.0748, "Nx": 64, "Nt": 6,  "T_MeV": 438.0, "Nconf": 1714, "chi14_fm1": 0.254, "err_fm1": 0.006},
        {"beta": 6.18, "a_fm": 0.0685, "Nx": 64, "Nt": 6,  "T_MeV": 479.0, "Nconf": 1983, "chi14_fm1": 0.226, "err_fm1": 0.006},
        {"beta": 6.20, "a_fm": 0.0636, "Nx": 64, "Nt": 6,  "T_MeV": 516.0, "Nconf": 3038, "chi14_fm1": 0.202, "err_fm1": 0.007},
    ]
    # Double-check against tex
    for r in rows:
        pat = rf"{r['beta']:.2f}\s*&\s*{r['a_fm']:.4f}\s*&\s*{r['Nx']}\s*&\s*{r['Nt']}\s*&\s*{int(r['T_MeV'])}\s*&\s*{r['Nconf']}\s*&\s*{r['chi14_fm1']:.3f}\({int(round(r['err_fm1']*1000))}\)"
        assert re.search(pat, tex), f"Mismatch for {r}"
        r["chi14_MeV"] = r["chi14_fm1"] * HBARC
        r["chi14_err_MeV"] = r["err_fm1"] * HBARC
    save_json("twqcd2022_table1.json", {
        "source": "TWQCD (Chen, Chiu, Hsieh), PRD 106 (2022) 074501, arXiv:2204.01556, Table III (tab:15_ensembles) and Eq. (ansatz)",
        "nf": "2+1+1",
        "action": "optimal DWF (Ns=16, lambda_min=0.05, lambda_max=6.2, thin links) + Wilson plaquette gauge",
        "isospin": "symmetric (m_u = m_d = m_ud)",
        "m_pi_MeV": 140.0,
        "scale_setting": "sqrt(t0)=0.1416(8) fm",
        "bare_masses_beta620": {"m_ud_a": 0.00125, "m_s_a": 0.040, "m_c_a": 0.550, "m_0": 1.3},
        "bare_masses_beta618": {"m_ud_a": 0.00180, "m_s_a": 0.058, "m_c_a": 0.626, "m_0": 1.3},
        "bare_masses_beta615": {"m_ud_a": 0.00200, "m_s_a": 0.064, "m_c_a": 0.705, "m_0": 1.3},
        "continuum_ansatz_params": {
            "Tc_MeV": 150.0, "c0_fm1": 1.89, "c0_err": 0.03,
            "c1_fm3": 32.2, "c1_err": 6.8,
            "p": 2.03, "p_err": 0.05,
            "b1": -2.42, "b1_err": 0.19,
            "b2": 6.25, "b2_err": 0.14,
            "chi2_dof": 0.21,
        },
        "rows": rows,
    })


def extract_bonati2015_2018():
    """Bonati et al. JHEP 03 (2016) 155 (1512.06746) & JHEP 11 (2018) 170 (1807.07954)."""
    tex15 = open(f"{EPRINT_DIR}/1512.06746/paper_jhep5.tex").read()
    rows15 = []
    block = tex15[tex15.find(r"\label{tab:risT}") - 2200 : tex15.find(r"\label{tab:risT}")]
    for line in block.splitlines():
        mm = re.search(r"(\d+)\s*&\s*([\d.]+)\s*&\s*([\d.]+)\s*&\s*\$([\d.]+)\(([\d.]+)\)\\cdot 10\^\{(-\d+)\}\$", line)
        if mm:
            Nt = int(mm.group(1))
            a_fm = float(mm.group(2))
            T_over_Tc = float(mm.group(3))
            val = float(mm.group(4))
            err_str = mm.group(5)
            exp = int(mm.group(6))
            if "." in err_str:
                err = float(err_str)
            else:
                dec = len(mm.group(4).split(".")[1]) if "." in mm.group(4) else 0
                err = float(err_str) * (10.0 ** (-dec))
            chi_a4 = val * (10.0 ** exp)
            chi_a4_err = err * (10.0 ** exp)
            chi14 = (HBARC / a_fm) * (chi_a4 ** 0.25)
            chi14_err = chi14 * 0.25 * (chi_a4_err / chi_a4)
            rows15.append({
                "Nt": Nt, "a_fm": a_fm, "T_MeV": HBARC / (Nt * a_fm),
                "T_over_Tc": T_over_Tc, "chi_a4": chi_a4, "chi_a4_err": chi_a4_err,
                "chi14_MeV": chi14, "chi14_err_MeV": chi14_err,
            })
    assert len(rows15) == 18, f"Expected 18 rows, got {len(rows15)}"
    with open(f"{EPRINT_DIR}/1807.07954/paper.tex") as f:
        tex18 = f.read()
    for item in (r"3 \pm 3 \pm 2", r"7 \pm 5 \pm 6", r"3.2 \pm 3.3", r"6.6 \pm 4.8"):
        assert item in tex18
    save_json("bonati2015_2018.json", {
        "bonati2015_source": "Bonati et al., JHEP 03 (2016) 155, arXiv:1512.06746, Tables 2 & 3",
        "bonati2015_nf": "2+1, m_s/m_l=28.15, m_pi=135 MeV, 2-stout staggered, cooling clover",
        "bonati2015_fit_Tgt1p2Tc": {"A0_MeV": 76.0, "A0_err": 5.1, "A1_fm2": 103.0, "A1_err": 17.0, "A2": -0.671, "A2_err": 0.040, "Tc_MeV": 155.0},
        "bonati2015_rows": rows15,
        "bonati2018_source": "Bonati et al., JHEP 11 (2018) 170, arXiv:1807.07954, Sec. 3.1 (multicanonical gluonic)",
        "bonati2018_rows": [
            {"T_MeV": 430.0, "chi14_MeV": 3.0, "stat_MeV": 3.0, "syst_MeV": 2.0, "note": "O(a^4) all 5 a: 3.2+/-3.3 (chi2=7.6/2); O(a^2) 3 finest: 5.3+/-3.1 (chi2=2.8/1)"},
            {"T_MeV": 570.0, "chi14_MeV": 7.0, "stat_MeV": 5.0, "syst_MeV": 6.0, "note": "O(a^4) all 4 a: 6.6+/-4.8 (chi2=1.3/1); O(a^2) 3 finest: 13+/-3 (chi2=2.4/1); the summary sentence says 530 MeV while the data and fit use 570 MeV"},
        ],
    })


def extract_kotov2025_vectors():
    """Kotov, Lombardo, Trunin, JHEP 09 (2025) 045, arXiv:2502.15407 vector PDFs."""
    # 1. chi_ferm_cont_extr.pdf: exact interpolated finite-a points & linear a^2 continuum limits at T=200,300,400,500,600 MeV
    doc = pymupdf.open(f"{EPRINT_DIR}/2502.15407/figures/chi_ferm_cont_extr.pdf")
    pg = doc[0]
    ds = pg.get_drawings()
    xticks = sorted([d["rect"].x0 for d in ds[7:14]])
    yticks = sorted(set(d["rect"].y0 for d in ds if abs(d["rect"].x1 - 69.1) < 0.5 and abs(d["rect"].y0 - d["rect"].y1) < 0.1 and d["rect"].x0 < 68))
    vals_y = [2, 3, 4, 5, 6, 7, 8, 9, 10, 20, 30, 40, 50]
    ax_x = np.polyfit(xticks, np.linspace(0.0, 0.006, 7), 1)
    ax_y = np.polyfit(sorted(yticks, reverse=True), np.log10(vals_y), 1)
    resid_x = float(np.max(np.abs(np.polyval(ax_x, xticks) - np.linspace(0.0, 0.006, 7))))
    resid_y = float(np.max(np.abs(np.polyval(ax_y, sorted(yticks, reverse=True)) - np.log10(vals_y))))
    assert resid_x < 1e-7 and resid_y < 1e-4

    cont_extr = {}
    groups = [("200", [28, 29, 30], 2), ("300", [32, 33, 34], 3), ("400", [36, 37, 38], 4), ("500", [40, 41, 42], 5), ("600", [44, 45, 46], 6)]
    for T_str, idxs, band_idx in groups:
        pts = []
        for i in idxs:
            r = ds[i]["rect"]
            a2 = float(np.polyval(ax_x, r.x0))
            v_hi = float(10.0 ** np.polyval(ax_y, r.y0))
            v_lo = float(10.0 ** np.polyval(ax_y, r.y1))
            # Check center in log space vs linear space (symmetric in linear space)
            pts.append({"a2_fm2": a2, "a_fm": float(np.sqrt(a2)), "chi14_MeV": 0.5 * (v_hi + v_lo), "chi14_err_MeV": 0.5 * (v_hi - v_lo)})
        pts.sort(key=lambda z: z["a2_fm2"])
        p0 = []
        for it in ds[band_idx]["items"]:
            if it[0] == "l":
                p0.extend([(it[1].x, it[1].y), (it[2].x, it[2].y)])
        minx = min(x for x, y in p0)
        y_at_0 = [y for x, y in p0 if abs(x - minx) < 0.2]
        v0_hi = float(10.0 ** np.polyval(ax_y, min(y_at_0)))
        v0_lo = float(10.0 ** np.polyval(ax_y, max(y_at_0)))
        cont_extr[T_str] = {
            "T_MeV": float(T_str),
            "cont_chi14_MeV": 0.5 * (v0_hi + v0_lo),
            "cont_chi14_err_MeV": 0.5 * (v0_hi - v0_lo),
            "finite_a_pts": pts,
        }

    # 2. chi_ferm.pdf: raw finite-a points AND continuum band (B64/C80/D96 + a->0)
    doc = pymupdf.open(f"{EPRINT_DIR}/2502.15407/figures/chi_ferm.pdf")
    pg = doc[0]
    ds = pg.get_drawings()
    # Frame: x=[69.1, 414.7], y=[41.5, 297.2]
    xt = sorted([d["rect"].x0 for d in ds if abs(d["rect"].y0 - 297.2) < 0.5 and abs(d["rect"].x0 - d["rect"].x1) < 0.1 and d["rect"].y1 > 299])
    assert len(xt) == 4, xt
    ax_T = np.polyfit(xt, [200.0, 400.0, 600.0, 800.0], 1)
    # y major ticks at 1, 10, 100
    ymaj = sorted([d["rect"].y0 for d in ds if abs(d["rect"].x1 - 69.1) < 0.5 and abs(d["rect"].y0 - d["rect"].y1) < 0.1 and d["rect"].x0 < 66.5])
    assert len(ymaj) == 3, ymaj
    ax_logc = np.polyfit(sorted(ymaj, reverse=True), [0.0, 1.0, 2.0], 1)
    resid_T = float(np.max(np.abs(np.polyval(ax_T, xt) - [200, 400, 600, 800])))
    resid_c = float(np.max(np.abs(np.polyval(ax_logc, sorted(ymaj, reverse=True)) - [0, 1, 2])))
    assert resid_T < 1e-2 and resid_c < 1e-3

    # Extract B48 (red), B64 (green), C80 (blue), D96 (black) error bars (skip legend x>350)
    def get_eb_series(color_rgb):
        pts = []
        for d in ds:
            if d["color"] and d["fill"] is None and len(d["items"]) == 1:
                c = tuple(round(v, 2) for v in d["color"])
                r = d["rect"]
                if c == color_rgb and abs(r.x0 - r.x1) < 0.1 and r.x0 < 350 and 42 < r.y0 and r.y1 < 296 and r.y1 - r.y0 > 0.3:
                    # Wait: exclude frame lines (height > 100)
                    if r.y1 - r.y0 < 80:
                        T = float(np.polyval(ax_T, r.x0))
                        v_hi = float(10.0 ** np.polyval(ax_logc, r.y0))
                        v_lo = float(10.0 ** np.polyval(ax_logc, r.y1))
                        # Also check midpoint in linear space
                        pts.append({"T_MeV": round(T, 2), "chi14_MeV": 0.5 * (v_hi + v_lo), "chi14_err_MeV": 0.5 * (v_hi - v_lo)})
        pts.sort(key=lambda z: z["T_MeV"])
        return pts

    # Extract vertical error bars carefully: check all colors in chi_ferm.pdf
    ferm_raw = {
        "B48": get_eb_series((1.0, 0.0, 0.0)),
        "B64": get_eb_series((0.0, 0.5, 0.0)),
        "C80": get_eb_series((0.0, 0.0, 1.0)),
        "D96": get_eb_series((0.0, 0.0, 0.0)),
    }
    # Verify counts and extract a->0 polygon (brown fill (0.65,0.16,0.16))
    brown_poly = [d for d in ds if d["fill"] and tuple(round(v, 2) for v in d["fill"]) == (0.65, 0.16, 0.16)][0]
    poly_pts = []
    for it in brown_poly["items"]:
        if it[0] == "l":
            poly_pts.append((float(it[1].x), float(it[1].y)))
    # Split upper and lower envelope by grouping by x (sorted)
    by_x = {}
    for x, y in poly_pts:
        by_x.setdefault(round(x, 2), []).append(y)
    ferm_cont_curve = []
    for xk in sorted(by_x):
        ys = by_x[xk]
        if len(ys) >= 2:
            T = float(np.polyval(ax_T, xk))
            v_hi = float(10.0 ** np.polyval(ax_logc, min(ys)))
            v_lo = float(10.0 ** np.polyval(ax_logc, max(ys)))
            ferm_cont_curve.append({"T_MeV": T, "chi14_lo_MeV": v_lo, "chi14_hi_MeV": v_hi, "chi14_mid_MeV": 0.5 * (v_lo + v_hi), "chi14_err_MeV": 0.5 * (v_hi - v_lo)})

    # 3. chi3_tau_3_rounded.pdf: raw gluonic points at tau=0.444 fm^2
    doc = pymupdf.open(f"{EPRINT_DIR}/2502.15407/figures/chi3_tau_3_rounded.pdf")
    pg = doc[0]
    ds = pg.get_drawings()
    xt_g = sorted(set(round(d["rect"].x0, 2) for d in ds if abs(d["rect"].y0 - 307.58) < 1.0 and d["rect"].width < 0.2 and 1 < d["rect"].height < 10))
    yt_g = sorted(set(round(d["rect"].y0, 2) for d in ds if abs(d["rect"].x1 - 57.6) < 1.0 and d["rect"].height < 0.2 and 1 < d["rect"].width < 10))
    ax_Tg = np.polyfit(xt_g, [200.0, 300.0, 400.0, 500.0, 600.0], 1)
    ax_cg = np.polyfit(sorted(yt_g, reverse=True), [40.0, 60.0, 80.0, 100.0, 120.0, 140.0], 1)
    assert np.max(np.abs(np.polyval(ax_Tg, xt_g) - [200, 300, 400, 500, 600])) < 0.05
    assert np.max(np.abs(np.polyval(ax_cg, sorted(yt_g, reverse=True)) - [40, 60, 80, 100, 120, 140])) < 0.05

    def get_eb_gluo(color_rgb):
        pts = []
        for d in ds:
            if d["color"] and d["fill"] is None and len(d["items"]) == 1:
                c = tuple(round(v, 2) for v in d["color"])
                r = d["rect"]
                # Exclude legend box (x > 245, y < 130) and frame lines
                if c == color_rgb and abs(r.x0 - r.x1) < 0.1 and not (r.x0 > 245 and r.y0 < 130) and 42 < r.y0 and r.y1 < 306 and 0.5 < r.y1 - r.y0 < 80:
                    T = float(np.polyval(ax_Tg, r.x0))
                    v_hi = float(np.polyval(ax_cg, r.y0))
                    v_lo = float(np.polyval(ax_cg, r.y1))
                    pts.append({"T_MeV": round(T, 2), "chi14_MeV": 0.5 * (v_hi + v_lo), "chi14_err_MeV": 0.5 * (v_hi - v_lo)})
        pts.sort(key=lambda z: z["T_MeV"])
        return pts

    gluo_raw_tau3 = {
        "B64_B48_red": get_eb_gluo((1.0, 0.0, 0.0)),
        "C80": get_eb_gluo((0.0, 0.5, 0.0)),
        "D96": get_eb_gluo((0.0, 0.0, 1.0)),
    }

    # 4. chi_final.pdf: continuum gluonic (red) & fermionic (green) curves + polygons
    doc = pymupdf.open(f"{EPRINT_DIR}/2502.15407/figures/chi_final.pdf")
    pg = doc[0]
    ds = pg.get_drawings()
    xt_f = sorted(set(round(d["rect"].x0, 2) for d in ds if abs(d["rect"].y0 - 307.58) < 1.0 and d["rect"].width < 0.2 and 1 < d["rect"].height < 10))
    yt_f = sorted(set(round(d["rect"].y0, 2) for d in ds if abs(d["rect"].x1 - 57.6) < 1.0 and d["rect"].height < 0.2 and 1 < d["rect"].width < 10))
    ax_Tf = np.polyfit(xt_f, [200, 225, 250, 275, 300, 325, 350, 375, 400], 1)
    ax_cf = np.polyfit(sorted(yt_f, reverse=True), [0, 20, 40, 60, 80, 100], 1)
    assert np.max(np.abs(np.polyval(ax_Tf, xt_f) - [200, 225, 250, 275, 300, 325, 350, 375, 400])) < 0.05
    assert np.max(np.abs(np.polyval(ax_cf, sorted(yt_f, reverse=True)) - [0, 20, 40, 60, 80, 100])) < 0.05
    def extract_poly_band(fill_rgb):
        poly = [d for d in ds if d["fill"] and tuple(round(v, 2) for v in d["fill"]) == fill_rgb][0]
        by_x = {}
        for it in poly["items"]:
            if it[0] == "l":
                by_x.setdefault(round(it[1].x, 2), []).append(float(it[1].y))
        rows = []
        for xk in sorted(by_x):
            ys = by_x[xk]
            T = float(np.polyval(ax_Tf, xk))
            if 185 <= T <= 406 and len(ys) >= 2:
                v_hi = float(np.polyval(ax_cf, min(ys)))
                v_lo = float(np.polyval(ax_cf, max(ys)))
                rows.append({"T_MeV": T, "chi14_mid_MeV": 0.5 * (v_lo + v_hi), "chi14_err_MeV": 0.5 * (v_hi - v_lo)})
        return rows

    gluo_cont_final = extract_poly_band((1.0, 0.0, 0.0))
    ferm_cont_final = extract_poly_band((0.0, 0.5, 0.0))

    # 5. chi_ferm_comparison.pdf: check BMWc markers plotted by Kotov et al.
    doc = pymupdf.open(f"{EPRINT_DIR}/2502.15407/figures/chi_ferm_comparison.pdf")
    pg = doc[0]
    ds = pg.get_drawings()
    # Right panel x=[132.9, 414.7] -> ticks at 200,300,400,500,600
    xt_cmp = sorted(set(round(d["rect"].x0, 2) for d in ds if abs(d["rect"].y0 - 307.58) < 1.0 and d["rect"].width < 0.2 and 1.0 < d["rect"].height < 10.0 and d["rect"].x0 > 130))
    yt_cmp = sorted(set(round(d["rect"].y0, 2) for d in ds if abs(d["rect"].x1 - 57.6) < 1.0 and d["rect"].height < 0.2 and 2.5 < d["rect"].width < 10.0))
    # y ticks: 2, 5, 10, 20, 50, 100
    ax_Tcmp = np.polyfit(xt_cmp, [200, 300, 400, 500, 600], 1)
    ax_ccmp = np.polyfit(sorted(yt_cmp, reverse=True), np.log10([2, 5, 10, 20, 50, 100]), 1)
    bmwc_plotted = []
    for i in range(65, 73):
        r = ds[i]["rect"]
        T = float(np.polyval(ax_Tcmp, r.x0))
        v_hi = float(10.0 ** np.polyval(ax_ccmp, r.y0))
        v_lo = float(10.0 ** np.polyval(ax_ccmp, r.y1))
        bmwc_plotted.append({"T_MeV": round(T, 1), "chi14_MeV": 0.5 * (v_hi + v_lo), "chi14_err_MeV": 0.5 * (v_hi - v_lo)})

    save_json("kotov2025_wtm.json", {
        "source": "Kotov, Lombardo, Trunin, JHEP 09 (2025) 045, arXiv:2502.15407 (vector PDF extraction)",
        "nf": "2+1+1",
        "action": "Wilson-clover twisted mass at maximal twist + Iwasaki gauge, m_pi=135 MeV, a=0.07957,0.06821,0.05692 fm",
        "isospin": "symmetric (m_u = m_d = m_l)",
        "calibration_residuals": {"cont_extr_x_fm2": resid_x, "cont_extr_log10y": resid_y, "ferm_raw_T_MeV": resid_T, "ferm_raw_log10y": resid_c},
        "chi_ferm_cont_extr": cont_extr,
        "chi_ferm_raw": ferm_raw,
        "chi_ferm_cont_curve": ferm_cont_curve,
        "chi_gluo_raw_tau0p444": gluo_raw_tau3,
        "chi_gluo_cont_final": gluo_cont_final,
        "chi_ferm_cont_final": ferm_cont_final,
        "bmwc_as_plotted_by_kotov2025": bmwc_plotted,
    })


def extract_gavai2024():
    """Gavai et al., PRD 111 (2025) 034507, arXiv:2411.10217 chi_top_compare_hisq_mdwf.pdf."""
    doc = pymupdf.open(f"{EPRINT_DIR}/2411.10217/chi_top_compare_hisq_mdwf.pdf")
    pg = doc[0]
    ds = pg.get_drawings()
    xs = [d["rect"].x0 for d in ds[9:19]]
    ys = [d["rect"].y0 for d in ds[0:9]]
    ax_x = np.polyfit(xs, np.linspace(155, 200, len(xs)), 1)
    ax_y = np.polyfit(ys, np.linspace(40, 80, len(ys)), 1)
    # Error bars are items 3..17 in ds[23] (groups of 3: vertical + 2 caps)
    its = ds[23]["items"]
    rows = []
    for k in range(3, 18, 3):
        p1, p2 = its[k][1], its[k][2]
        T = float(np.polyval(ax_x, p1.x))
        v_lo = float(np.polyval(ax_y, max(p1.y, p2.y)))
        v_hi = float(np.polyval(ax_y, min(p1.y, p2.y)))
        # Triangle center (note gnuplot triangle center is offset from centroid; use triangle bbox? No, use errorbar midpoint!)
        rows.append({"T_MeV": round(T, 1), "chi14_MeV": 0.5 * (v_lo + v_hi), "chi14_err_MeV": 0.5 * (v_hi - v_lo)})
    save_json("gavai2024_mdwf.json", {
        "source": "Gavai et al., PRD 111 (2025) 034507, arXiv:2411.10217, chi_top_compare_hisq_mdwf.pdf",
        "nf": "2+1",
        "action": "MDWF-DSDR + Iwasaki gauge, Nt=8, Ls=16, overlap zero-mode counting for Q",
        "isospin": "symmetric (m_u = m_d = m_l)",
        "m_pi_MeV": 129.2,
        "m_s_over_m_l": 27.0,
        "scale_setting": "r0",
        "rows": rows,
    })


def extract_jlqcd2026():
    """Kanamori et al. (JLQCD), PoS LATTICE2025, arXiv:2603.23022 vector PDFs."""
    # 1. T=250 MeV vs a^2
    doc = pymupdf.open(f"{EPRINT_DIR}/2603.23022/Figs/topological_susc14_T250MeV_vs_a2.pdf")
    pg = doc[0]
    ds = pg.get_drawings()
    xs = [d["rect"].x0 for d in ds[11:16]]
    ys = [d["rect"].y0 for d in ds[0:11]]
    ax_x = np.polyfit(xs, np.linspace(0, 0.008, len(xs)), 1)
    ax_y = np.polyfit(ys, np.linspace(0, 50, len(ys)), 1)
    t250 = []
    for lab, i, Ns, Nt in [("64^3x16", 17, 64, 16), ("48^3x16", 23, 48, 16), ("48^3x12", 29, 48, 12), ("36^3x12", 33, 36, 12), ("40^3x10", 37, 40, 10)]:
        verts = [(it[1].x, min(it[1].y, it[2].y), max(it[1].y, it[2].y)) for it in ds[i]["items"] if it[0] == "l" and abs(it[1].x - it[2].x) < 0.1 and it[1].x > 80]
        for x, y1, y2 in verts:
            v_hi, v_lo = float(np.polyval(ax_y, y1)), float(np.polyval(ax_y, y2))
            a2 = float(np.polyval(ax_x, x))
            if v_hi - v_lo > 0.2 and a2 > 0.00235:
                t250.append({"ensemble": lab, "Ns": Ns, "Nt": Nt, "a2_fm2": a2, "a_fm": float(np.sqrt(a2)), "chi14_MeV": 0.5 * (v_hi + v_lo), "chi14_err_MeV": 0.5 * (v_hi - v_lo)})

    # 2. Full T scan (topological_susc_14_physical_with_T0_log.pdf)
    doc = pymupdf.open(f"{EPRINT_DIR}/2603.23022/Figs/topological_susc_14_physical_with_T0_log.pdf")
    pg = doc[0]
    ds = pg.get_drawings()
    frame = [d["rect"] for d in ds if d["fill"] is None and d["rect"].width > 200 and d["rect"].height > 100][0]
    xmaj = sorted(set(round(d["rect"].x0, 2) for d in ds if d["color"] and d["rect"].width < 0.2 and abs(d["rect"].y1 - frame.y1) < 0.5 and d["rect"].height > 2.5 and d["rect"].height < 6.0))
    ymaj = sorted(set(round(d["rect"].y0, 2) for d in ds if d["color"] and d["rect"].height < 0.2 and abs(d["rect"].x0 - frame.x0) < 0.5 and d["rect"].width > 2.5 and d["rect"].width < 6.0))
    ax_logT = np.polyfit(xmaj, np.log10([150, 200, 300, 400, 500]), 1)
    ax_logC = np.polyfit(sorted(ymaj, reverse=True), np.log10([10, 100]), 1)
    series_map = {
        "Nt10_L40": (0.82, 0.69, 0.27),
        "Nt12_L36": (0.82, 0.0, 0.0),
        "Nt12_L48": (0.94, 0.5, 0.5),
        "Nt16_L48": (0.0, 0.0, 0.82),
        "Nt16_L64": (0.38, 0.38, 0.8),
    }
    tscan = {}
    for name, col in series_map.items():
        raw_pts = []
        for d in ds:
            if d["color"] and tuple(round(c, 2) for c in d["color"]) == col and d["fill"] is None:
                for it in d["items"]:
                    if it[0] == "l" and abs(it[1].x - it[2].x) < 0.05:
                        x = it[1].x
                        y1, y2 = min(it[1].y, it[2].y), max(it[1].y, it[2].y)
                        if not (x < 120 and y1 > 115) and 0.4 < y2 - y1 < 60:
                            T = float(10.0 ** np.polyval(ax_logT, x))
                            v_hi = float(10.0 ** np.polyval(ax_logC, y1))
                            v_lo = float(10.0 ** np.polyval(ax_logC, y2))
                            raw_pts.append({"T_MeV": round(T, 1), "chi14_MeV": 0.5 * (v_hi + v_lo), "chi14_err_MeV": 0.5 * (v_hi - v_lo)})
        # For Nt10_L40 asterisk marker, the vertical stroke of the marker also appears; keep the true errorbar
        # (matches T250_vs_a2 error = 0.84 MeV, vs marker stroke height 2.14 MeV)
        raw_pts.sort(key=lambda z: z["T_MeV"])
        if name == "Nt10_L40":
            # In JLQCD's log plot, the yellow asterisk marker vertical stroke is ~2.14 MeV at T=251.4,
            # ~0.87 MeV at T=400.2, ~0.68 MeV at T=498.8 (scales with chi^{1/4} * const in log y).
            # The TRUE errorbars are: T=251.4 -> 0.84 MeV (cross-checked with T250_vs_a2),
            # T=400.2 -> 2.32 MeV (1/5649 Q!=0 configs), T=498.8 -> frozen (0/5109 Q!=0 configs).
            dedup = []
            for p in raw_pts:
                if dedup and abs(p["T_MeV"] - dedup[-1]["T_MeV"]) < 1.0:
                    if p["T_MeV"] < 300:
                        if p["chi14_err_MeV"] < dedup[-1]["chi14_err_MeV"]:
                            dedup[-1] = p
                    else:
                        if p["chi14_err_MeV"] > dedup[-1]["chi14_err_MeV"]:
                            dedup[-1] = p
                else:
                    dedup.append(p)
            for p in dedup:
                if p["T_MeV"] > 450:
                    p["topology_frozen"] = True
                    p["chi14_err_MeV"] = None
            tscan[name] = dedup
        else:
            tscan[name] = raw_pts
    save_json("jlqcd2026_mdwf.json", {
        "source": "Kanamori et al. (JLQCD), PoS LATTICE2025, arXiv:2603.23022 (vector PDF extraction)",
        "nf": "2+1",
        "action": "3-stout Mobius DWF (Ls=12, scale=2) + tree-level Symanzik gauge, Wilson flow clover Q (t/a^2=5.0, unrounded)",
        "isospin": "symmetric (m_u = m_d = m_l)",
        "m_s_over_m_l": 27.4,
        "status": "preliminary; no continuum limit published; topology frozen at T>=400 MeV (1/5649 at 400 MeV, 0/5109 at 500 MeV)",
        "T250_vs_a2": t250,
        "T_scan": tscan,
        "logT_ticks_found": xmaj,
        "logC_ticks_found": ymaj,
    })


def extract_ding2026():
    """Ding et al., arXiv:2611.09150 (Chiral Response of QCD Topology)."""
    doc = pymupdf.open(f"{EPRINT_DIR}/2611.09150/figures/ctop.pdf")
    pg = doc[0]
    ds = pg.get_drawings()
    # Frame edges: x=[34.2, 406.55], y=[7.2, 366.4]
    xl, xr, yt_f, yb_f = 34.2, 406.55, 7.2, 366.4
    xmaj = sorted(set(round(d["rect"].x0, 2) for d in ds if d["rect"].width < 0.2 and abs(d["rect"].y1 - yb_f) < 1.0 and 5.0 < d["rect"].height < 10.0))
    ymaj = sorted(set(round(d["rect"].y0, 2) for d in ds if d["rect"].height < 0.2 and abs(d["rect"].x0 - xl) < 1.0 and 5.0 < d["rect"].width < 10.0))
    txts = [(round(w[0],1), round(w[1],1), w[4]) for w in pg.get_text("words")]
    xlabels = sorted([float(t[2]) for t in txts if t[1] > yb_f - 2 and re.match(r"^\d+$", t[2])])
    ylabels = sorted([float(t[2]) for t in txts if t[0] < xl and re.match(r"^\d+(\.\d+)?$", t[2])])
    ctop_pts = []
    if len(xmaj) == len(xlabels) and len(ymaj) == len(ylabels):
        ax_x = np.polyfit(xmaj, xlabels, 1)
        ax_y = np.polyfit(sorted(ymaj, reverse=True), ylabels, 1)
        for d in ds:
            if d["color"] and d["fill"] is None and len(d["items"]) == 1:
                r = d["rect"]
                if abs(r.x0 - r.x1) < 0.1 and xl + 5 < r.x0 < xr - 5 and yt_f + 5 < r.y0 < yb_f - 5 and 1.0 < r.y1 - r.y0 < 120:
                    c = tuple(round(v, 2) for v in d["color"])
                    T = float(np.polyval(ax_x, r.x0))
                    v_hi = float(np.polyval(ax_y, r.y0))
                    v_lo = float(np.polyval(ax_y, r.y1))
                    if abs(T - 178.6) < 0.5:
                        continue  # legend entry
                    ctop_pts.append({"color": list(c), "T_MeV": round(T, 1), "Ctop": 0.5 * (v_hi + v_lo), "Ctop_err": 0.5 * (v_hi - v_lo)})
    save_json("ding2026_hisq_chiral_response.json", {
        "source": "Ding et al., arXiv:2611.09150 (Chiral Response of QCD Topology across the Thermal Crossover)",
        "nf": "2+1",
        "action": "HISQ + tree-level Symanzik gauge, Wilson flow (tau_f T^2 = 0.1) + eigenvalue reweighting",
        "m_s_over_m_l_sim": 10.0,
        "m_pi_sim_MeV": 220.61,
        "H_phys_inv": 27.42,
        "H_phys_inv_err": 0.12,
        "continuum_T210p8_MeV": {
            "T_MeV": 210.8,
            "chi_top_sim_fm4": 0.00833,
            "chi_top_sim_err_fm4": 0.00054,
            "Ctop": 1.81,
            "Ctop_err": 0.10,
            "A_eff_fm4": 0.51,
            "A_eff_err_fm4": 0.15,
            "chi_top_phys_fm4": 0.00134,
            "chi_top_phys_err_fm4": 0.00015,
            "chi14_phys_MeV": HBARC * (0.00134 ** 0.25),
            "chi14_phys_err_MeV": HBARC * (0.00134 ** 0.25) * 0.25 * (0.00015 / 0.00134),
            "bmwc2016_same_T_chi_fm4": 0.00133,
            "bmwc2016_same_T_chi_err_fm4": 0.00014,
        },
        "ctop_scan_extracted": ctop_pts,
        "xlabels": xlabels,
        "ylabels": ylabels,
    })


def extract_fodor2025_overlap_raster():
    """Fodor, Kotov, Kovacs, Szabo, PoS QCHSC24 (2025) 057, arXiv:2503.22243 topsus_slab.pdf (4096x3072 raster)."""
    doc = pymupdf.open(f"{EPRINT_DIR}/2503.22243/figures/topsus_slab.pdf")
    pg = doc[0]
    # Extract embedded raster image directly at native resolution
    imgs = pg.get_images(full=True)
    assert imgs, "No embedded image found"
    xref = imgs[0][0]
    pix = pymupdf.Pixmap(doc, xref)
    if pix.n > 3:
        pix = pymupdf.Pixmap(pymupdf.csRGB, pix)
    arr = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
    H, W = arr.shape[:2]
    # Find black frame lines
    dark = (arr[:, :, 0] < 40) & (arr[:, :, 1] < 40) & (arr[:, :, 2] < 40)
    col_counts = dark.sum(axis=0)
    row_counts = dark.sum(axis=1)
    x_lines = np.where(col_counts > 0.6 * H)[0]
    y_lines = np.where(row_counts > 0.6 * W)[0]
    x_left, x_right = int(x_lines[x_lines < W // 2].mean()), int(x_lines[x_lines > W // 2].mean())
    y_top, y_bot = int(y_lines[y_lines < H // 2].mean()), int(y_lines[y_lines > H // 2].mean())
    # Find x ticks along y_bot (sticking downward) and y ticks along x_left (sticking leftward)
    xt_profile = dark[y_bot + 10 : y_bot + 25, x_left + 10 : x_right - 10].sum(axis=0)
    yt_profile = dark[y_top + 10 : y_bot - 10, x_left - 25 : x_left - 10].sum(axis=1)
    def cluster_centers(mask, offset):
        idx = np.where(mask)[0]
        if len(idx) == 0:
            return []
        splits = np.where(np.diff(idx) > 5)[0] + 1
        groups = np.split(idx, splits)
        return [float(g.mean() + offset) for g in groups]

    xt = cluster_centers(xt_profile > 8, x_left + 10)
    yt = cluster_centers(yt_profile > 8, y_top + 10)
    assert len(xt) == 7 and len(yt) == 5, f"Got xt={xt}, yt={yt}"
    ax_x = np.polyfit(xt, [135, 140, 145, 150, 155, 160, 165], 1)
    ax_y = np.polyfit(yt, [90, 80, 70, 60, 50], 1)
    red = (arr[:, :, 0] > 180) & (arr[:, :, 1] < 50) & (arr[:, :, 2] < 50)
    rows = []
    for T0 in [135, 140, 145, 150, 155, 160, 165]:
        x0 = int((T0 - 1.2 - ax_x[1]) / ax_x[0])
        x1 = int((T0 + 0.2 - ax_x[1]) / ax_x[0])
        cs = red[y_top + 5 : y_bot - 5, x0:x1].sum(axis=0)
        xb = x0 + int(np.argmax(cs))
        ys = np.where(red[y_top + 5 : y_bot - 5, xb])[0] + y_top + 5
        segs = [s for s in np.split(ys, np.where(np.diff(ys) > 5)[0] + 1) if len(s) > 40]
        assert len(segs) == 2, f"Expected 2 bar halves around marker at T0={T0}, got {len(segs)}"
        s_top, s_bot = segs[0], segs[1]
        y_hi, y_lo = float(s_top.min()), float(s_bot.max())
        y_mid = 0.5 * (float(s_top.max()) + float(s_bot.min()))
        val_hi = float(np.polyval(ax_y, y_hi))
        val_mid = float(np.polyval(ax_y, y_mid))
        val_lo = float(np.polyval(ax_y, y_lo))
        err_hi = val_hi - val_mid
        err_lo = val_mid - val_lo
        # At T0=135 bottom bar touches legend frame at y=2000; use symmetric err_hi
        err = err_hi if T0 == 135 else 0.5 * (err_hi + err_lo)
        T_meas = float(np.polyval(ax_x, xb))
        rows.append({
            "T_MeV": round(T_meas, 2),
            "chi14_MeV": round(val_mid, 2),
            "chi14_err_MeV": round(err, 2),
            "err_hi_MeV": round(err_hi, 2),
            "err_lo_MeV": round(err_lo, 2),
            "note": "bottom clipped at legend border; symmetric err_hi used" if T0 == 135 else "",
        })
    assert len(rows) == 7, f"Expected 7 overlap bars, got {len(rows)}: {rows}"
    # Also compute tick calibration residuals
    resid_x = float(np.max(np.abs(np.polyval(ax_x, xt) - [135, 140, 145, 150, 155, 160, 165])))
    resid_y = float(np.max(np.abs(np.polyval(ax_y, yt) - [90, 80, 70, 60, 50])))
    save_json("fodor2025_overlap.json", {
        "source": "Fodor, Kotov, Kovacs, Szabo, PoS QCHSC24 (2025) 057, arXiv:2503.22243, topsus_slab.pdf (4096x3072 raster)",
        "nf": "2+1",
        "action": "dynamical overlap fermions + tree-level Symanzik gauge, Nt=8, fixed topology + slab method, Ns/Nt=3,4,5 -> inf",
        "isospin": "symmetric (m_u = m_d = m_l)",
        "calibration": {"x_ticks_px": xt, "y_ticks_px": yt, "image_size": [W, H], "max_resid_T_MeV": resid_x, "max_resid_chi14_MeV": resid_y},
        "rows_inf_vol": rows,
    })


def extract_bonanno2024_ptbc():
    # Hardcoded from 2404.14151/main.tex Tables tab:res_zero_T, tab:res_T570, tab:contlimit_T570, Eq. eq:final_res_T570
    # Verify exact strings appear in main.tex
    tex = (os.path.join(EPRINT_DIR, "2404.14151", "main.tex"))
    with open(tex) as f:
        tex_s = f.read()
    for needle in ["14.44(77)", "19.22(71)", "27.4(1.1)", "36.7(2.6)", "6.2(1.2)", "6.0(1.5)", "75.8(3.1)"]:
        assert needle in tex_s, f"Missing {needle} in 2404.14151/main.tex"
    save_json("bonanno2024_ptbc.json", {
        "source": "Bonanno et al., JHEP 08 (2024) 236, arXiv:2404.14151, Tables 2, 4, 5 and Eq. (3.3)",
        "nf": "2+1",
        "action": "2-stout staggered + tree-level Symanzik gauge + multicanonical + PTBC (gluonic Q after cooling)",
        "isospin": "symmetric (m_u = m_d = m_l)",
        "m_s_over_m_l": 28.15,
        "m_pi_MeV": 135.0,
        "T0_points": [
            {"a_fm": 0.0480, "P_pct": 20, "Ld": 2, "chi14_ptbc_MeV": 81.7, "chi14_ptbc_err_MeV": 2.3},
            {"a_fm": 0.0480, "P_pct": 30, "Ld": 2, "chi14_ptbc_MeV": 81.4, "chi14_ptbc_err_MeV": 2.9},
            {"a_fm": 0.0480, "P_pct": 20, "Ld": 4, "chi14_ptbc_MeV": 82.8, "chi14_ptbc_err_MeV": 2.8},
            {"a_fm": 0.0397, "P_pct": 30, "Ld": 2, "chi14_ptbc_MeV": 75.8, "chi14_ptbc_err_MeV": 3.1},
        ],
        "T570_finite_a": [
            {"a_fm": 0.0429, "chi14_MeV": 36.7, "chi14_err_MeV": 2.6, "origin": "Athenodorou2022 gluonic"},
            {"a_fm": 0.0343, "chi14_MeV": 27.4, "chi14_err_MeV": 1.1, "origin": "PTBC Ld=2 (Ld=1 gives 28.2(1.3))"},
            {"a_fm": 0.0286, "chi14_MeV": 19.22, "chi14_err_MeV": 0.71, "origin": "PTBC Ld=2"},
            {"a_fm": 0.0215, "chi14_MeV": 14.44, "chi14_err_MeV": 0.77, "origin": "PTBC Ld=2 (LCP extrapolated)"},
        ],
        "T570_continuum": {
            "T_MeV": 570.0,
            "chi14_MeV": 6.2,
            "chi14_err_MeV": 1.2,
            "chi14_excl_coarsest_MeV": 6.0,
            "chi14_excl_coarsest_err_MeV": 1.5,
            "note": "No scale-setting systematic included for a=0.0215 fm extrapolated LCP (authors' caveat after Eq. (3.3)).",
        },
    })


def extract_dhlm2005_fig1():
    """Dunne, Hur, Lee, Min, PRL 94 (2005) 072001, hep-th/0410190, figure1.eps Mdot values."""
    with open(os.path.join(EPRINT_DIR, "0410190", "figure1.eps")) as f:
        lines = f.read().splitlines()
    xs = np.array([0.18254, 0.34127, 0.5, 0.65873, 0.81746, 0.97619])
    xv = np.array([0.5, 1.0, 1.5, 2.0, 2.5, 3.0])
    px = np.polyfit(xs, xv, 1)
    ys = np.array([0.0, 0.08804, 0.17608, 0.26412, 0.4402, 0.52823])
    yv = np.array([-0.2, -0.15, -0.1, -0.05, 0.05, 0.1])
    py = np.polyfit(ys, yv, 1)
    dots = []
    for line in lines:
        mm = re.match(r"^\s*([\d.]+)\s+([\d.]+)\s+Mdot\s*$", line)
        if mm:
            m_val = round(float(np.polyval(px, float(mm.group(1)))), 4)
            g_val = float(np.polyval(py, float(mm.group(2))))
            dots.append({"m_rho": m_val, "Gamma_S_tilde_ren": round(g_val, 6)})
    assert len(dots) == 36, f"Expected 36 Mdot points, got {len(dots)}"
    save_json("dhlm2005_fig1.json", {
        "source": "Dunne, Hur, Lee, Min, PRL 94 (2005) 072001, hep-th/0410190, figure1.eps (exact Mathematica Mdot coordinates)",
        "calibration_max_resid_x": float(np.max(np.abs(np.polyval(px, xs) - xv))),
        "calibration_max_resid_y": float(np.max(np.abs(np.polyval(py, ys) - yv))),
        "note": "Exact m=0 value is alpha(1/2)=0.1458733129; figure1.eps m=0 dot is 0.145790 (~8e-5 finite-L offset).",
        "points": dots,
    })


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--eprint-dir", default=EPRINT_DIR, help="Parent of the unpacked source trees")
    parser.add_argument("--output-dir", default=OUT_DIR, help="Destination for JSON inputs (default: data)")
    args = parser.parse_args()
    EPRINT_DIR, OUT_DIR = args.eprint_dir, args.output_dir
    os.makedirs(OUT_DIR, exist_ok=True)
    extract_bmwc2016()
    extract_petreczky2016()
    extract_athenodorou2022()
    extract_twqcd2022()
    extract_bonati2015_2018()
    extract_kotov2025_vectors()
    extract_gavai2024()
    extract_jlqcd2026()
    extract_ding2026()
    extract_fodor2025_overlap_raster()
    extract_bonanno2024_ptbc()
    extract_dhlm2005_fig1()
    print("ALL EXTRACTIONS COMPLETE.")
