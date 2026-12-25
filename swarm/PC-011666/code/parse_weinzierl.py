#!/usr/bin/env python3
"""Parse LO (A), NLO (B), and NNLO (C) coefficients for T (1-T), C, and y_23
from Weinzierl (2009), arXiv:0904.1077 (JHEP 06 (2009) 041) LaTeX source."""
import json
import re
import sys
from pathlib import Path

SRC_TEX = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".tmp/triage-shapes/src/0904.1077/eventshapes.tex")
OUT_JSON = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("submission/PC-011666/data/weinzierl_nnlo.json")


def parse_val_err(cell: str):
    """Parse LaTeX like '$2.5797(2) \\cdot 10^{1}$' or '$0$' -> (val, err)."""
    s = cell.strip().replace("$", "").strip()
    if s in ("0", "0.0", "-", ""):
        return 0.0, 0.0
    m = re.match(r"^([+-]?\d+(?:\.\d+)?)(?:\((\d+)\))?(?:\s*\\cdot\s*10\^\{?([+-]?\d+)\}?)?$", s)
    if not m:
        raise ValueError(f"Cannot parse cell: {cell!r}")
    num_str, err_str, exp_str = m.groups()
    exp = int(exp_str) if exp_str is not None else 0
    scale = 10.0 ** exp
    val = float(num_str) * scale
    if err_str is not None:
        ndec = len(num_str.split(".")[1]) if "." in num_str else 0
        err = float(err_str) * (10.0 ** (-ndec)) * scale
    else:
        err = 0.0
    return val, err


def extract_table(tex: str, label: str):
    idx = tex.find(f"\\label{{{label}}}")
    if idx < 0:
        raise KeyError(f"Label {label} not found")
    # Search backwards for \begin{table} and forwards for \end{table}
    start = tex.rfind("\\begin{table}", 0, idx)
    end = tex.find("\\end{table}", idx)
    block = tex[start:end]
    m_tab = re.search(r"\\begin\{tabular\}.*?\n(.*?)\\end\{tabular\}", block, re.S)
    if not m_tab:
        raise ValueError(f"No tabular in {label}")
    rows = []
    for line in m_tab.group(1).splitlines():
        line = line.strip()
        if not line.startswith("$"):
            continue
        if "\\frac" in line or "\\ln" in line or "(1-T)" in line:
            continue
        line = re.sub(r"\\\\.*$", "", line).strip()
        cols = [c.strip() for c in line.split("&")]
        if len(cols) != 4:
            continue
        try:
            x_val, _ = parse_val_err(cols[0])
        except ValueError:
            continue
        a_val, a_err = parse_val_err(cols[1])
        b_val, b_err = parse_val_err(cols[2])
        c_val, c_err = parse_val_err(cols[3])
        rows.append({
            "x": x_val,
            "xA": a_val, "xA_err": a_err,
            "xB": b_val, "xB_err": b_err,
            "xC": c_val, "xC_err": c_err,
        })
    return rows


def main():
    tex = SRC_TEX.read_text(errors="ignore")
    # Verify A_tot, B_tot normalization from text
    m_atot = re.search(r"A_\{tot\}\s*=\s*([^\n]+)", tex)
    thrust = extract_table(tex, "table_thrust")
    c_a = extract_table(tex, "table_Cparameter_a")
    c_b = extract_table(tex, "table_Cparameter_b")
    c_all = c_a + c_b
    y23 = extract_table(tex, "table_y23")

    # Sort increasing in x
    thrust.sort(key=lambda r: r["x"])
    c_all.sort(key=lambda r: r["x"])
    y23.sort(key=lambda r: r["x"])

    # Sanity checks on bin widths and endpoints
    # Thrust: bin width 0.01, x = 0.005 .. 0.445
    dtau = [round(thrust[i+1]["x"] - thrust[i]["x"], 6) for i in range(len(thrust)-1)]
    assert all(abs(d - 0.01) < 1e-6 for d in dtau), f"Bad thrust spacing: {set(dtau)}"
    dC = [round(c_all[i+1]["x"] - c_all[i]["x"], 6) for i in range(len(c_all)-1)]
    assert all(abs(d - 0.01) < 1e-6 for d in dC), f"Bad C spacing: {set(dC)}"
    dlny = [round(y23[i+1]["x"] - y23[i]["x"], 6) for i in range(len(y23)-1)]
    assert all(abs(d - 0.25) < 1e-6 for d in dlny), f"Bad y23 spacing: {set(dlny)}"

    # Also store heavy-jet mass and jet rates just for reference checks
    out = {
        "source": "S. Weinzierl, JHEP 06 (2009) 041, arXiv:0904.1077",
        "normalization": "(O/sigma_0) dsigma/dO = (as/2pi) O dA/dO + (as/2pi)^2 O dB/dO + (as/2pi)^3 O dC/dO, mu = Q, n_f = 5",
        "note_y23": "x = ln(y_23), bin width Delta(ln y_23) = 0.25; column values are y_23 dA/dy_23 = dA/d(ln y_23)",
        "T": {"bin_width": 0.01, "x_type": "tau=1-T", "rows": thrust},
        "C": {"bin_width": 0.01, "x_type": "C", "rows": c_all},
        "y3": {"bin_width": 0.25, "x_type": "ln(y_23)", "rows": y23},
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Wrote {OUT_JSON}: T={len(thrust)} bins, C={len(c_all)} bins, y3={len(y23)} bins")
    for k in ("T", "C", "y3"):
        r0 = out[k]["rows"][0]
        rm = out[k]["rows"][len(out[k]["rows"])//2]
        rl = out[k]["rows"][-1]
        print(f"  {k}: first={r0['x']} (xA={r0['xA']:.4g}), mid={rm['x']} (xA={rm['xA']:.4g}, xB={rm['xB']:.4g}, xC={rm['xC']:.4g}), last={rl['x']} (xA={rl['xA']:.4g})")


if __name__ == "__main__":
    main()
