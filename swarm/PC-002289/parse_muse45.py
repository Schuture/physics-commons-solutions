#!/usr/bin/env python3
"""
Parse Sánchez-Menguiano et al. (2020, MNRAS 492, 4149, arXiv:2001.03450)
Table 1 (45 VLT/MUSE spiral galaxies) directly from ./.tmp/PC-002289/2001.03450.html
into submission/PC-002289/data/muse45_sanchez20.csv.
"""
import csv
import html
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
IN_HTML = ROOT / ".tmp" / "PC-002289" / "2001.03450.html"
OUT_CSV = Path(__file__).resolve().parent / "data" / "muse45_sanchez20.csv"
OUT_CSV.parent.mkdir(parents=True, exist_ok=True)


def extract_pm_value(s):
    """Extract (val, err) from arXiv HTML MathML+LaTeX cell, preserving exact sign."""
    s = html.unescape(s).replace("\u2212", "-").replace("\u2013", "-").replace("\u2014", "—")
    # Prefer the exact LaTeX token `val \pm err` where the sign is glued to the number
    m = re.search(r"([+-]?\d+(?:\.\d+)?)\s*\\pm\s*(\d+(?:\.\d+)?)", s)
    if m:
        return float(m.group(1)), float(m.group(2))
    # Fallback: collapse space after sign before ±
    s_compact = re.sub(r"([+-])\s+(\d)", r"\1\2", s)
    m = re.search(r"([+-]?\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)", s_compact)
    if m:
        return float(m.group(1)), float(m.group(2))
    return float("nan"), float("nan")


def extract_scalar(s):
    """Extract a single float from arXiv HTML MathML+LaTeX cell (last token = clean LaTeX)."""
    s = html.unescape(s).replace("\u2212", "-").replace("\u2013", "-")
    s = re.sub(r"([+-])\s+(\d)", r"\1\2", s)
    nums = re.findall(r"[+-]?\d+(?:\.\d+)?", s)
    if not nums:
        return float("nan")
    return float(nums[-1])


def clean_cat(s):
    s = html.unescape(s).strip()
    if s in ("—", "–", "-", "", "\u2014", "\u2013"):
        return "NA"
    return s


def main():
    txt = IN_HTML.read_text(errors="replace")
    tbl = re.search(r"<table.*?</table>", txt, re.S | re.I)
    assert tbl is not None
    trs = re.findall(r"<tr[^>]*>(.*?)</tr>", tbl.group(0), re.S | re.I)
    rows = []
    for tr in trs:
        tds = [re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", c)).strip()
               for c in re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", tr, re.S | re.I)]
        if len(tds) < 9:
            continue
        raw_name = html.unescape(tds[0]).replace("\u2013", "-").strip()
        if not raw_name or raw_name in ("Name", "(a)") or raw_name.startswith("Note"):
            continue
        has_star_flag = int("⋆" in raw_name or "*" in raw_name)
        name = re.sub(r"\s*[⋆*]+\s*$", "", raw_name).strip()
        morph = extract_scalar(tds[1])
        z = extract_scalar(tds[2])
        res_pc = extract_scalar(tds[3])
        log_mstar = extract_scalar(tds[4])
        arm_class = clean_cat(tds[5])
        bar_class = clean_cat(tds[6])
        doh_hii, e_hii = extract_pm_value(tds[7])
        doh_sp, e_sp = extract_pm_value(tds[8])
        rows.append(dict(
            galaxy=name, has_star_flag=has_star_flag,
            morph_T=morph, z=z, res_pc=res_pc, log_mstar=log_mstar,
            arm_class=arm_class, bar_class=bar_class,
            doh_hii=doh_hii, e_doh_hii=e_hii, doh_sp=doh_sp, e_doh_sp=e_sp,
        ))
    assert len(rows) == 45, f"Expected 45 MUSE galaxies, got {len(rows)}"
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows)} MUSE galaxies -> {OUT_CSV}")
    for r in rows[:6]:
        print(" ", r)
    # Verify summary statistics against Sánchez-Menguiano+20 text
    import math
    hii_pos = sum(1 for r in rows if not math.isnan(r["doh_hii"]) and r["doh_hii"] - r["e_doh_hii"] > 0)
    hii_neg = sum(1 for r in rows if not math.isnan(r["doh_hii"]) and r["doh_hii"] + r["e_doh_hii"] < 0)
    hii_zero = sum(1 for r in rows if not math.isnan(r["doh_hii"]) and abs(r["doh_hii"]) <= r["e_doh_hii"])
    hii_gt0 = sum(1 for r in rows if not math.isnan(r["doh_hii"]) and r["doh_hii"] > 0)
    hii_lt0 = sum(1 for r in rows if not math.isnan(r["doh_hii"]) and r["doh_hii"] < 0)
    sp_valid = [r for r in rows if not math.isnan(r["doh_sp"])]
    sp_pos = sum(1 for r in sp_valid if r["doh_sp"] - r["e_doh_sp"] > 0)
    sp_neg = sum(1 for r in sp_valid if r["doh_sp"] + r["e_doh_sp"] < 0)
    sp_zero = sum(1 for r in sp_valid if abs(r["doh_sp"]) <= r["e_doh_sp"])
    print(f"HII (N={len(rows)}): >0={hii_gt0}, <0={hii_lt0}; >1sig pos={hii_pos}, <1sig neg={hii_neg}, within 1sig={hii_zero}")
    print(f"Spaxel (N={len(sp_valid)}): >1sig pos={sp_pos}, <1sig neg={sp_neg}, within 1sig={sp_zero}")
    print("Arm counts:", {k: sum(r["arm_class"] == k for r in rows) for k in sorted(set(r["arm_class"] for r in rows))})
    print("Bar counts:", {k: sum(r["bar_class"] == k for r in rows) for k in sorted(set(r["bar_class"] for r in rows))})


if __name__ == "__main__":
    main()
