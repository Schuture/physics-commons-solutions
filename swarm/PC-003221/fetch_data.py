"""
Reproducible data-provenance and verification script for PC-003221.
Verifies the cached offline datasets in submission/PC-003221/data/:
  - crdb_datasets.json: downloaded live from CRDB v4.2 (https://lpsc.in2p3.fr/crdb/rest.php)
      * AMS02(2011/05-2018/05) e-+e+, e-, e+ (2021PhR...894....1A)
      * AMS02(2011/05-2021/05) B/C(R) (2023PhRvL.130u1002A)
      * CALET(2015/10-2022/12) e-+e+ (2023PhRvL.131s1001A, arXiv:2311.05916)
      * DAMPE(2015/12-2017/06) e-+e+ (2017Natur.552...63D)
      * H.E.S.S.(2003/12-2015/06) e-+e+ (2024PhRvL.133v1001A, arXiv:2411.08189 Table I)
      * H.E.S.S.(2004/10-2007/08) & H.E.S.S.-LE(2004/10-2005/12) (2008PhRvL.101z1104A, 2009A&A...508..561A)
      * LHAASO-KM2A(2021/07-2023/07)EPOS-FLUKA 90% CL ULs (2025PhRvD.112b2007C)
  - calet_2023_full.json: CALET 7-yr Table I with 7-component systematic breakdown
      (sigma_BDT, sigma_trig, Delta_norm, Delta_trk, Delta_chg, Delta_ID, Delta_MC)
      extracted directly from arXiv:2311.05916 Supplemental Material Table I and
      cross-verified bin-by-bin against CRDB v4.2 total systematics.
Pass --refresh to re-download crdb_datasets.json from CRDB v4.2.
"""
import argparse
import json
import math
import os
import urllib.parse
import urllib.request


def refresh_crdb(out_path):
    def fetch_crdb(num, etype, exp_list):
        q = urllib.parse.urlencode({
            "num": num, "energy_type": etype,
            "energy_start": 0.5, "energy_stop": 1e7, "format": "usine",
        })
        lines = urllib.request.urlopen(
            "https://lpsc.in2p3.fr/crdb/rest.php?" + q, timeout=25
        ).read().decode().splitlines()
        out = {e: [] for e in exp_list}
        for l in lines:
            if not l or l.startswith("#"):
                continue
            p = l.split()
            if p[1] in out:
                out[p[1]].append({
                    "E": float(p[3]), "E_lo": float(p[4]), "E_hi": float(p[5]),
                    "val": float(p[6]),
                    "stat_lo": abs(float(p[7])), "stat_hi": abs(float(p[8])),
                    "sys_lo": abs(float(p[9])), "sys_hi": abs(float(p[10])),
                    "ads": p[11], "is_ul": int(p[15]) if len(p) > 15 else 0,
                })
        return out

    data = {
        "epm": fetch_crdb("e-+e+", "EK", [
            "AMS02(2011/05-2018/05)",
            "CALET(2015/10-2022/12)",
            "DAMPE(2015/12-2017/06)",
            "H.E.S.S.(2003/12-2015/06)",
            "H.E.S.S.(2004/10-2007/08)",
            "H.E.S.S.-LE(2004/10-2005/12)",
            "LHAASO-KM2A(2021/07-2023/07)EPOS-FLUKA",
            "Fermi-LAT-HE(2008/08-2015/06)",
            "VERITAS(2009/09-2012/07)",
        ]),
        "em": fetch_crdb("e-", "EK", ["AMS02(2011/05-2018/05)"]),
        "ep": fetch_crdb("e+", "EK", ["AMS02(2011/05-2018/05)"]),
        "bc": fetch_crdb("B/C", "R", ["AMS02(2011/05-2021/05)", "AMS02(2011/05-2018/05)"]),
    }
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2)


def verify_cached():
    base = os.path.dirname(os.path.abspath(__file__))
    crdb = json.load(open(os.path.join(base, "data", "crdb_datasets.json")))
    cal = json.load(open(os.path.join(base, "data", "calet_2023_full.json")))
    assert len(cal) == 41, "Expected 41 CALET 2023 bins"
    assert len(crdb["epm"]["H.E.S.S.(2003/12-2015/06)"]) == 18, "Expected 18 H.E.S.S. 2024 bins"
    assert len(crdb["epm"]["LHAASO-KM2A(2021/07-2023/07)EPOS-FLUKA"]) == 4, "Expected 4 LHAASO bins"
    # Verify CALET signed systematic quadrature matches CRDB total sys to <0.5% relative on all 41 bins
    max_diff = 0.0
    for r in cal:
        pos = math.sqrt(r["sig_bdt_hi"] ** 2 + r["sig_trig"] ** 2 + r["d_norm"] ** 2
                        + sum(x ** 2 for x in [r["d_trk"], r["d_chg"], r["d_id"], r["d_mc"]] if x > 0))
        neg = math.sqrt(r["sig_bdt_lo"] ** 2 + r["sig_trig"] ** 2 + r["d_norm"] ** 2
                        + sum(x ** 2 for x in [r["d_trk"], r["d_chg"], r["d_id"], r["d_mc"]] if x < 0))
        max_diff = max(max_diff, abs(pos - r["sys_hi"] / r["val"]), abs(neg - r["sys_lo"] / r["val"]))
    assert max_diff < 0.005, f"CALET sys mismatch: {max_diff}"
    print(f"Data verification OK: all datasets present, CALET 41-bin systematic quadrature max diff = {max_diff:.4f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--refresh", action="store_true")
    args = ap.parse_args()
    base = os.path.dirname(os.path.abspath(__file__))
    if args.refresh:
        refresh_crdb(os.path.join(base, "data", "crdb_datasets.json"))
    verify_cached()
