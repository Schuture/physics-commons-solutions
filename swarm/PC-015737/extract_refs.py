#!/usr/bin/env python3
"""Extract reference tables from downloaded arXiv LaTeX sources into JSON."""
import json, re, os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = ""
OUT = os.path.join(HERE, "data")
os.makedirs(OUT, exist_ok=True)

def parse_num(s):
    s = s.strip().replace("\\,", "").replace("~", "").replace(" ", "")
    s = s.replace("$-$", "-").replace("$", "").replace("\u2212", "-")
    m = re.match(r"^([+-]?[0-9]+(?:\.[0-9]+)?)(?:\(([0-9]+)\))?$", s)
    if not m:
        raise ValueError(f"Cannot parse number: {s!r}")
    return m.group(1), m.group(2)

# 1. Extract Table VIII from 2611.30481 (BO curves for HD+)
tex_2611 = open(f"{ROOT}/.tmp/refs/PC-015737/src_2611.30481/hdplus_hfs_BO.tex").read()
m8 = re.search(r"\\label\{tab:VIII\}.*?\\hline(.*?)\\end\{tabular\}", tex_2611, re.S)
tab8 = []
for line in m8.group(1).splitlines():
    line = line.strip().rstrip("\\").strip()
    if not line or "\\centt{" in line:
        continue
    cols = [c.strip() for c in line.split("&")]
    if len(cols) == 7:
        R = float(cols[0])
        vals = [parse_num(c)[0] for c in cols[1:]]
        tab8.append({
            "R": R,
            "E2": vals[0], "E4": vals[1], "E5": vals[2],
            "A4": vals[3], "A6": vals[4], "A7": vals[5]
        })
assert len(tab8) == 52, f"Expected 52 rows in Table VIII, got {len(tab8)}"

# 2. Extract Tables X and XI from 2611.30481 (nonadiabatic HD+ contact densities)
def parse_tab_x_xi(label):
    m = re.search(rf"\\label\{{{label}\}}.*?\\hline(.*?)\\end\{{tabular\}}", tex_2611, re.S)
    rows = []
    for line in m.group(1).splitlines():
        line = line.strip().rstrip("\\").strip()
        if not line:
            continue
        cols = [c.strip() for c in line.split("&")]
        if len(cols) == 7:
            rows.append({
                "v": int(cols[0]), "L": int(cols[1]),
                "rho": parse_num(cols[2])[0],
                "Abar_Hz": parse_num(cols[3])[0],
                "A6_Hz": parse_num(cols[4])[0],
                "A7_Hz": parse_num(cols[5])[0],
                "A_Hz": parse_num(cols[6])[0],
            })
    assert len(rows) == 40, f"Expected 40 rows in {label}, got {len(rows)}"
    return rows

tabX = parse_tab_x_xi("tab:X")
tabXI = parse_tab_x_xi("tab:XI")

# 3. Extract Table I from 2612.07783 (nonadiabatic H2+ energies and contact densities)
tex_2612 = open(f"{ROOT}/.tmp/refs/PC-015735/src_2612.07783/hdpluswf39.tex").read()
m1 = re.search(r"\\label\{tab:states\}.*?\\cent\{\\langle\\pi\\delta\^\{\(3\)\}\(\\vec r_A\)\\rangle\}\s*\\\\(.*?)\\end\{tabular\}", tex_2612, re.S)
tab_h2p = []
for line in m1.group(1).splitlines():
    line = line.strip().rstrip("\\").strip()
    if not line or "\\noalign" in line:
        continue
    cols = [c.strip() for c in line.split("&")]
    if len(cols) == 5:
        tab_h2p.append({
            "v": int(cols[0]), "L": int(cols[1]), "N": int(cols[2]),
            "E_au": parse_num(cols[3])[0],
            "rho": parse_num(cols[4])[0],
        })
assert len(tab_h2p) == 24, f"Expected 24 rows in H2+ Table I, got {len(tab_h2p)}"

# 4. Extract 2107.14497 SM Tables (a7se, a7VP, a8se, a8_2loop) for HD+
tex_sm = open(f"{ROOT}/.tmp/refs/PC-015737/src_2107.14497/anc/a7_a8_adiabat_SM.tex").read()
def parse_vl_block(label):
    m = re.search(rf"\\begin\{{tabular\}}.*?\n(.*?)\\end\{{tabular\}}\s*\\caption\{{.*?\\label\{{{label}\}}", tex_sm, re.S)
    # Find the last tabular before label
    idx = tex_sm.find(f"\\label{{{label}}}")
    start = tex_sm.rfind("\\begin{tabular}", 0, idx)
    end = tex_sm.rfind("\\end{tabular}", 0, idx)
    block = tex_sm[start:end]
    data = {}
    cur_v = None
    for line in block.splitlines():
        line = line.strip().rstrip("\\").strip()
        if not line or "\\hline" in line or "$L=0" in line or "\\begin" in line:
            continue
        cols = [c.strip() for c in line.split("&")]
        if len(cols) == 7:
            if cols[0].startswith("$v="):
                cur_v = int(cols[0].split("=")[1].strip("$"))
            key = cols[1].strip("$").replace("\\rm ", "").replace("{", "").replace("}", "").replace("^", "_")
            for L in range(5):
                val_s = cols[2+L].replace("$-$", "-").replace("$", "").strip()
                data.setdefault(f"{cur_v},{L}", {})[key] = float(val_s)
    return data

# Also extract Table 1 (m alpha^6 rel) from SM
idx_rel = tex_sm.find("{\\bf 1.}")
end_rel = tex_sm.find("{\\bf 2.}")
sm_rel = {}
m_rel = re.search(r"\\begin\{tabular\}.*?\n(.*?)\\end\{tabular\}", tex_sm[idx_rel:end_rel], re.S)
cur_v = None
for line in m_rel.group(1).splitlines():
    line = line.strip().rstrip("\\").strip()
    if not line or "\\hline" in line or "$~~~L=0" in line:
        continue
    cols = [c.strip() for c in line.split("&")]
    if len(cols) == 7:
        if cols[0].startswith("$v="):
            cur_v = int(cols[0].split("=")[1].strip("$"))
        key = cols[1].strip("$").replace("\\Delta ", "").replace("\\rm ", "").replace("{", "").replace("}", "").replace("^", "_")
        for L in range(5):
            sm_rel.setdefault(f"{cur_v},{L}", {})[key] = float(cols[2+L].replace("$-$", "-").replace("$", "").strip())

sm_data = {
    "rel_a6": sm_rel,
    "a7se": parse_vl_block("tab:a7se"),
    "a7vp": parse_vl_block("tab:a7VP"),
    "a8se": parse_vl_block("tab:a8se"),
    "a8_2loop": parse_vl_block("tab:a8_2loop"),
}

# Save everything
with open(f"{OUT}/ref_2611_tabVIII.json", "w") as f:
    json.dump(tab8, f, indent=1)
with open(f"{OUT}/ref_2611_hdplus_rho.json", "w") as f:
    json.dump({"ep": tabX, "ed": tabXI}, f, indent=1)
with open(f"{OUT}/ref_2612_h2plus.json", "w") as f:
    json.dump(tab_h2p, f, indent=1)
with open(f"{OUT}/ref_2107_hdplus_sm.json", "w") as f:
    json.dump(sm_data, f, indent=1)

print("Extracted OK:")
print("  tabVIII:", len(tab8), "R range:", tab8[0]["R"], "..", tab8[-1]["R"])
print("  tabX (ep):", len(tabX), "tabXI (ed):", len(tabXI))
print("  H2+ tabI:", len(tab_h2p))
for k, v in sm_data.items():
    print(f"  SM {k}: {len(v)} states, sample (0,0)={v.get('0,0')}")
