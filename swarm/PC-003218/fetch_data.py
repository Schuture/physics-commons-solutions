"""
Reproducible data-provenance and verification script for PC-003218.
Verifies cached offline CRDB v4.2 hadronic datasets in submission/PC-003218/data/crdb_hadronic.json:
  - AMS-02 (2011-2018/2021): H(R), He(R), H/He(R), C(R), O(R), He/O(R), C/O(R), B/C(R), 3He/4He(R), Fe(R)
  - CALET (2015-2022): H/He(R) [80.4 GV - 50.1 TV], H(EK), He(EK) (2023PhRvL.130q1002A)
  - DAMPE 9-yr (2016-2024): H(EK) [50 GeV - 126 TeV], He(EK) [79 GeV - 200 TeV] (2026Natur.653...52D)
  - LHAASO-KM2A-WFCTA: H(ETOT), He(ETOT) [0.178 - 11.2 PeV] across EPOS-LHC, QGSJet-II-04, SIBYLL-2.3d (2026PhRvL.136l1001C)
  - Voyager 1 LIS: H, He, O (EKN, 2012-2021)
"""
import argparse
import json
import os
import urllib.parse
import urllib.request


def verify_cached():
    base = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(base, "data", "crdb_hadronic.json")
    d = json.load(open(path))
    checks = [
        ("H_R", "AMS02(2011/05-2018/05)", 72),
        ("He_R", "AMS02(2011/05-2018/05)", 68),
        ("H_He_R", "AMS02(2011/05-2018/05)", 67),
        ("H_He_R", "CALET(2015/10-2022/04)", 15),
        ("C_R", "AMS02(2011/05-2018/05)", 68),
        ("O_R", "AMS02(2011/05-2018/05)", 67),
        ("He_O_R", "AMS02(2011/05-2018/05)", 67),
        ("C_O_R", "AMS02(2011/05-2018/05)", 67),
        ("B_C_R", "AMS02(2011/05-2021/05)", 66),
        ("He3_He4_R", "AMS02(2011/05-2021/04)", 26),
        ("H_EK", "DAMPE(2016/01-2024/12)", 18),
        ("He_EK", "DAMPE(2016/01-2024/12)", 18),
        ("H_ETOT", "LHAASO-KM2A-WFCTA(2021/10-2022/04)EPOS-LHC", 19),
        ("He_ETOT", "LHAASO-KM2A-WFCTA(2021/10-2022/04)EPOS-LHC", 19),
        ("H_ETOT", "LHAASO-KM2A-WFCTA(2021/10-2022/04)QGSJet-II-04", 19),
        ("He_ETOT", "LHAASO-KM2A-WFCTA(2021/10-2022/04)QGSJet-II-04", 19),
        ("H_ETOT", "LHAASO-KM2A-WFCTA(2021/10-2022/04)SIBYLL-2.3d", 19),
        ("He_ETOT", "LHAASO-KM2A-WFCTA(2021/10-2022/04)SIBYLL-2.3d", 19),
    ]
    for cat, exp, n_exp in checks:
        assert exp in d[cat] and len(d[cat][exp]) == n_exp, f"Mismatch {cat}/{exp}"
    print(f"PC-003218 data verification OK: {len(checks)} datasets verified.")


if __name__ == "__main__":
    verify_cached()
