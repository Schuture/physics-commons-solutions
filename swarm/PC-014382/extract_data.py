#!/usr/bin/env python3
"""Build self-contained world near-threshold J/psi differential cross-section dataset
and lattice QCD GFF reference table in submission/PC-014382/data/.

Sources:
- GlueX 2023 (Phys. Rev. C 108, 025201; arXiv:2304.03845): official HEPData ins2649988 JSON.
- CLAS12 2026 (Phys. Rev. C 113, 065203; arXiv:2602.22128): Table 5 & Table 6 (exact published values).
- J/psi-007 e+e- 2023 (Nature 615, 813; arXiv:2207.05212): vector-extracted from official PDF
  Cross-Section-Fit-MZ-joined.pdf in arXiv:2602.14416 (cross-checked to <=0.004 GeV against
  Nature 2023 Table 1 & Table 3 and marker count 94 vs arXiv:2207.05212 Figure_2.pdf).
- J/psi-007 mu+mu- 2026 (arXiv:2602.14416): vector-extracted from official PDF
  Cross-Section-Fit-MZ-joined.pdf in arXiv:2602.14416 (60 points).
- Lattice QCD: PHS 2022 (Phys. Rev. D 105, 054509; arXiv:2107.10368, Table 4) and
  HPS 2024 (Phys. Rev. Lett. 132, 251904; arXiv:2310.08484, Table 3).
"""
import json, math, os

ROOT = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(ROOT, "..", ".."))
TMP = os.path.join(REPO, ".tmp", "PC-014382")
OUT_DIR = os.path.join(ROOT, "data")
os.makedirs(OUT_DIR, exist_ok=True)


def load_gluex23():
    diff = []
    for fn, E_bin in [
        ("gluex23_893.json", [8.20, 9.28]),
        ("gluex23_986.json", [9.28, 10.36]),
        ("gluex23_1082.json", [10.36, 11.44]),
    ]:
        d = json.load(open(os.path.join(TMP, fn)))
        for row in d["values"]:
            tb = row["x"][0]
            tmean = float(row["y"][0]["value"])
            Emean = float(row["y"][1]["value"])
            ds = float(row["y"][2]["value"])
            ed = {e["label"]: float(e["symerror"]) for e in row["y"][2]["errors"]}
            diff.append({
                "exp": "GlueX23",
                "E_lo": E_bin[0], "E_hi": E_bin[1], "E_mean": Emean,
                "t_lo": float(tb["low"]), "t_hi": float(tb["high"]), "abs_t": tmean,
                "dsdt": ds, "stat": ed["stat"], "syst": ed["syst"],
                "err": round(math.hypot(ed["stat"], ed["syst"]), 6),
                "provenance": "HEPData ins2649988 (exact table)",
            })
    dtot = json.load(open(os.path.join(TMP, "gluex23_tot.json")))
    tot = []
    for row in dtot["values"]:
        eb = row["x"][0]
        ed = {e["label"]: float(e["symerror"]) for e in row["y"][0]["errors"]}
        tot.append({
            "exp": "GlueX23",
            "E_lo": float(eb["low"]), "E_hi": float(eb["high"]),
            "E_mean": round(0.5 * (float(eb["low"]) + float(eb["high"])), 3),
            "sigma": float(row["y"][0]["value"]),
            "stat": ed["stat"], "syst": ed["syst"],
            "err": round(math.hypot(ed["stat"], ed["syst"]), 6),
        })
    return diff, tot


def load_clas12_26():
    # Exact values from Table 6 of arXiv:2602.22128v2 (Phys. Rev. C 113, 065203)
    raw = [
        (8.20, 9.28, 0.77, 1.00, 0.90, 8.95, 0.473, 0.316, 0.225),
        (8.20, 9.28, 1.00, 1.50, 1.24, 8.92, 0.221, 0.054, 0.044),
        (8.20, 9.28, 1.50, 2.00, 1.70, 8.88, 0.097, 0.026, 0.023),
        (8.20, 9.28, 2.00, 2.50, 2.23, 8.90, 0.089, 0.023, 0.019),
        (8.20, 9.28, 2.50, 4.50, 2.98, 8.92, 0.030, 0.010, 0.008),
        (9.28, 10.00, 0.50, 0.75, 0.64, 9.71, 0.506, 0.201, 0.146),
        (9.28, 10.00, 0.75, 1.00, 0.87, 9.68, 0.451, 0.088, 0.100),
        (9.28, 10.00, 1.00, 1.25, 1.12, 9.67, 0.457, 0.070, 0.073),
        (9.28, 10.00, 1.25, 1.50, 1.37, 9.66, 0.305, 0.057, 0.080),
        (9.28, 10.00, 1.50, 1.75, 1.60, 9.67, 0.175, 0.043, 0.029),
        (9.28, 10.00, 1.75, 2.00, 1.87, 9.68, 0.189, 0.045, 0.055),
        (9.28, 10.00, 2.00, 2.50, 2.22, 9.65, 0.105, 0.026, 0.022),
        (9.28, 10.00, 2.50, 3.00, 2.72, 9.64, 0.098, 0.025, 0.024),
        (9.28, 10.00, 3.00, 6.00, 3.81, 9.64, 0.023, 0.006, 0.004),
        (10.00, 10.60, 0.50, 0.70, 0.60, 10.30, 1.176, 0.291, 0.356),
        (10.00, 10.60, 0.70, 0.90, 0.80, 10.29, 0.991, 0.179, 0.300),
        (10.00, 10.60, 0.90, 1.10, 1.00, 10.29, 0.609, 0.143, 0.179),
        (10.00, 10.60, 1.10, 1.30, 1.19, 10.25, 0.575, 0.137, 0.156),
        (10.00, 10.60, 1.30, 1.60, 1.43, 10.27, 0.354, 0.078, 0.135),
        (10.00, 10.60, 1.60, 2.00, 1.78, 10.25, 0.213, 0.060, 0.037),
        (10.00, 10.60, 2.00, 3.00, 2.36, 10.25, 0.136, 0.027, 0.034),
    ]
    diff = [{
        "exp": "CLAS12_26",
        "E_lo": elo, "E_hi": ehi, "E_mean": em,
        "t_lo": tlo, "t_hi": thi, "abs_t": tm,
        "dsdt": ds, "stat": st, "syst": sy,
        "err": round(math.hypot(st, sy), 6),
        "provenance": "arXiv:2602.22128 Table 6 (exact table)",
    } for elo, ehi, tlo, thi, tm, em, ds, st, sy in raw]
    raw_tot = [
        (8.20, 8.65, 8.45, 0.107, 0.037, 0.031),
        (8.65, 8.90, 8.78, 0.146, 0.051, 0.037),
        (8.90, 9.05, 8.97, 0.280, 0.076, 0.080),
        (9.05, 9.20, 9.13, 0.373, 0.081, 0.070),
        (9.20, 9.50, 9.36, 0.456, 0.060, 0.110),
        (9.50, 9.70, 9.60, 0.526, 0.078, 0.116),
        (9.70, 10.00, 9.82, 0.783, 0.083, 0.153),
        (10.00, 10.20, 10.08, 1.050, 0.106, 0.181),
        (10.20, 10.40, 10.29, 1.233, 0.159, 0.312),
        (10.40, 10.60, 10.52, 1.220, 0.363, 0.405),
    ]
    tot = [{
        "exp": "CLAS12_26",
        "E_lo": elo, "E_hi": ehi, "E_mean": em,
        "sigma": sig, "stat": st, "syst": sy,
        "err": round(math.hypot(st, sy), 6),
    } for elo, ehi, em, sig, st, sy in raw_tot]
    return diff, tot


def load_jpsi007():
    d = json.load(open(os.path.join(TMP, "jpsi007_clean.json")))
    ee = [{
        "exp": "Jpsi007_ee",
        "E_lo": r["E_lo"], "E_hi": r["E_hi"], "E_mean": r["E_mean"],
        "abs_t": r["abs_t"], "dsdt": r["dsdt"], "err": r["err"],
        "clipped_bot": r["clipped_bot"],
        "provenance": "Vector-extracted from arXiv:2602.14416 Fig. 2 PDF; validated vs Nature 2023 Tables 1 & 3",
    } for r in d["ee"]]
    mm = [{
        "exp": "Jpsi007_mm",
        "E_lo": r["E_lo"], "E_hi": r["E_hi"], "E_mean": r["E_mean"],
        "abs_t": r["abs_t"], "dsdt": r["dsdt"], "err": r["err"],
        "clipped_bot": r["clipped_bot"],
        "provenance": "Vector-extracted from arXiv:2602.14416 Fig. 2 PDF (total stat+p2p error)",
    } for r in d["mm"]]
    return ee, mm


def main():
    gx_d, gx_t = load_gluex23()
    cl_d, cl_t = load_clas12_26()
    ee, mm = load_jpsi007()
    # Overall scale uncertainties from publications:
    # GlueX23: 19.5% (Table 1 of 2304.03845)
    # CLAS12_26: sqrt(10.39^2 + 4.00^2 + 1.20^2)% = 11.20% (Table 1 of 2602.22128)
    # Jpsi007_ee: 4.0% (Methods of 2207.05212)
    # Jpsi007_mm: 4.6% (Sec. II of 2602.14416)
    out = {
        "scale_uncertainties": {
            "GlueX23": 0.195,
            "CLAS12_26": round(math.sqrt(0.1039**2 + 0.0400**2 + 0.0120**2), 5),
            "Jpsi007_ee": 0.040,
            "Jpsi007_mm": 0.046,
        },
        "differential": {
            "GlueX23": gx_d,
            "CLAS12_26": cl_d,
            "Jpsi007_ee": ee,
            "Jpsi007_mm": mm,
        },
        "total": {
            "GlueX23": gx_t,
            "CLAS12_26": cl_t,
        },
        "lattice_mu2GeV": {
            "PHS22_tripole": {
                "ref": "Pefkou, Hackett, Shanahan, PRD 105, 054509 (2022), arXiv:2107.10368 Table 4",
                "m_pi_MeV": 450,
                "A_g_0": [0.429, 0.039], "m_Ag": [1.641, 0.043],
                "B_g_0": [0.097, 0.026], "m_Bg": [4.0, 2.5],
                "D_g_0": [-1.93, 0.53], "m_Dg": [1.07, 0.12],
                "C_g_0": [-0.4825, 0.1325], "m_Cg": [1.07, 0.12],
                "power": 3,
            },
            "HPS24_dipole": {
                "ref": "Hackett, Pefkou, Shanahan, PRL 132, 251904 (2024), arXiv:2310.08484 Table 3",
                "m_pi_MeV": 170,
                "A_g_0": [0.501, 0.027], "m_Ag": [1.262, 0.018],
                "A_q_0": [0.510, 0.025], "m_Aq": [1.477, 0.044],
                "J_g_0": [0.255, 0.013], "m_Jg": [1.399, 0.049],
                "J_q_0": [0.251, 0.021], "m_Jq": [1.62, 0.13],
                "D_g_0": [-2.57, 0.84], "m_Dg": [0.538, 0.065],
                "D_q_0": [-1.30, 0.49], "m_Dq": [0.81, 0.14],
                "C_g_0": [-0.6425, 0.21], "m_Cg": [0.538, 0.065],
                "C_q_0": [-0.325, 0.1225], "m_Cq": [0.81, 0.14],
                "power": 2,
            },
            "CT18_Ag0_mu2": {"val": 0.414, "err": 0.008, "ref": "Hou et al., PRD 103, 014013 (2021)"},
        },
        "counts": {
            "GlueX23": len(gx_d),
            "CLAS12_26": len(cl_d),
            "Jpsi007_ee": len(ee),
            "Jpsi007_mm": len(mm),
            "total_diff": len(gx_d) + len(cl_d) + len(ee) + len(mm),
        },
    }
    path = os.path.join(OUT_DIR, "jpsi_world_data.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    print(f"Wrote {path}: counts={out['counts']}")


if __name__ == "__main__":
    main()
