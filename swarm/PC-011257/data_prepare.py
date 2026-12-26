#!/usr/bin/env python3
"""Prepare and validate clean offline datasets for PC-011257.

Sources:
1. Kang, Chen & Wu (2014), ApJS 215, 5 (arXiv:1409.3233), Tables 1 & 2 parsed from arXiv HTML.
2. Rodrigues et al. (2024), A&A 681, A119 (arXiv:2307.13024), model_parameters.csv
   from https://github.com/xrod/lephad-blazars (commit bc3731f2a59ac58c68a82698c28df9b32e442ec0).
   NOTE: In the upstream CSV, `Fermi Name` is corrupted (every row is '3FGL J2036.8-2830').
   We flag and drop it from primary keys, keying on `CGRABS Name` (324 unique).
"""
import csv
import hashlib
import html
import json
import math
import os
import re
from collections import Counter

ROOT = os.path.dirname(os.path.abspath(__file__))
WS = os.path.abspath(os.path.join(ROOT, "..", ".."))
DATA_DIR = os.path.join(ROOT, "data")
os.makedirs(DATA_DIR, exist_ok=True)

KANG_HTML = os.path.join(WS, ".tmp", "papers", "full_1409.3233.html")
XROD_CSV = os.path.join(WS, ".tmp", "xrod_model_parameters.csv")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_val_err(s):
    """Parse '1.09 \\pm 0.24', '17.83^{+60.96}_{-15.83}', '45.51', or '…'."""
    s = s.strip()
    if s in ("…", "...", "", "-", "–"):
        return (math.nan, math.nan, math.nan)
    # Remove trailing footnote letters like '0.78a', '1.03a'
    s_clean = re.sub(r"([0-9])[a-z]$", r"\1", s)
    m = re.match(r"^([+-]?[0-9.]+)\s*\\pm\s*([0-9.]+)$", s_clean)
    if m:
        v, e = float(m.group(1)), float(m.group(2))
        return (v, e, e)
    m = re.match(
        r"^([+-]?[0-9.]+)\s*\^\{\+?([0-9.]+)\}\s*_\{\-?([0-9.]+)\}$", s_clean
    )
    if m:
        v, ep, em = float(m.group(1)), float(m.group(2)), float(m.group(3))
        return (v, ep, em)
    m = re.match(r"^([+-]?[0-9.]+)$", s_clean)
    if m:
        return (float(m.group(1)), 0.0, 0.0)
    raise ValueError(f"Cannot parse value/err string: {s!r}")


def parse_kang2014():
    with open(KANG_HTML, "r", encoding="utf-8") as f:
        raw = f.read()

    tabs = re.findall(r"<table[^>]*>.*?</table>", raw, re.S)

    def parse_tbl(tb):
        rows = []
        for r in re.findall(r"<tr[^>]*>(.*?)</tr>", tb, re.S):
            cells = []
            for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", r, re.S):
                c = re.sub(
                    r'<math[^>]*alttext="([^"]*)"[^>]*>.*?</math>',
                    r"\1",
                    c,
                    flags=re.S,
                )
                c = html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", c))).strip()
                cells.append(c)
            rows.append(cells)
        return rows

    t1 = parse_tbl(tabs[0])[3:]
    t2 = parse_tbl(tabs[7])[3:]
    assert len(t1) == 30 and len(t2) == 30, f"Expected 30 rows, got {len(t1)}, {len(t2)}"

    out_rows = []
    max_pjet_err = 0.0
    for r1, r2 in zip(t1, t2):
        # Verify J2000 name matches row-for-row
        jname = r1[0].strip()
        assert jname == r2[0].strip(), f"Row mismatch: {jname} vs {r2[0]}"
        # Table 1 cols: 0 Jname, 1 Source, 2 z, 3 tvar, 4 delta_var, 5 blank,
        # 6 B, 7 delta, 8 gmin, 9 gb(1e3), 10 p1, 11 p2, 12 N0(1e4), 13 chi2_IR, 14 blank, 15 chi2_BLR, 16 data
        tvar, _, _ = parse_val_err(r1[3])
        tvar_used = 1.0 if math.isnan(tvar) else tvar
        dvar, _, _ = parse_val_err(r1[4])
        B, B_ep, B_em = parse_val_err(r1[6])
        delta, delta_ep, delta_em = parse_val_err(r1[7])
        gmin, gmin_ep, gmin_em = parse_val_err(r1[8])
        gb_k, gb_ep, gb_em = parse_val_err(r1[9])
        p1, p1_ep, p1_em = parse_val_err(r1[10])
        p2, p2_ep, p2_em = parse_val_err(r1[11])
        N0_1e4, N0_ep, N0_em = parse_val_err(r1[12])
        chi2_ir = float(r1[13])
        chi2_blr = float(r1[15])
        z = float(r1[2])

        # Table 2 cols: 0 Jname, 1 F151(Jy), 2 logP151, 3 logPjet, 4 logPB, 5 logPe, 6 logPp, 7 logPr, 8 logPp_prime, 9 eta
        F151 = float(r2[1])
        logP151 = float(r2[2])
        logPjet, logPjet_e, _ = parse_val_err(r2[3])
        logPB, logPB_e, _ = parse_val_err(r2[4])
        logPe, logPe_e, _ = parse_val_err(r2[5])
        logPp, logPp_e, _ = parse_val_err(r2[6])
        logPr, logPr_e, _ = parse_val_err(r2[7])
        logPp_pr, logPp_pr_e, _ = parse_val_err(r2[8])
        eta_k, eta_k_e, _ = parse_val_err(r2[9])

        # Internal consistency check: P_jet = P_p + P_e + P_B
        psum = math.log10(10 ** logPB + 10 ** logPe + 10 ** logPp)
        max_pjet_err = max(max_pjet_err, abs(psum - logPjet))

        out_rows.append(
            {
                "j2000_name": jname,
                "source_name": r1[1].strip(),
                "z": z,
                "t_var_day": tvar,
                "t_var_used_day": tvar_used,
                "delta_var": dvar,
                "B_G": B,
                "B_err_G": 0.5 * (B_ep + B_em),
                "delta": delta,
                "delta_err": 0.5 * (delta_ep + delta_em),
                "gamma_min": gmin,
                "gamma_min_ep": gmin_ep,
                "gamma_min_em": gmin_em,
                "gamma_b": gb_k * 1e3,
                "gamma_b_err": 0.5 * (gb_ep + gb_em) * 1e3,
                "p1": p1,
                "p1_err": 0.5 * (p1_ep + p1_em),
                "p2": p2,
                "p2_err": 0.5 * (p2_ep + p2_em),
                "N0_cm3": N0_1e4 * 1e4,
                "N0_err_cm3": 0.5 * (N0_ep + N0_em) * 1e4,
                "chi2_IR": chi2_ir,
                "chi2_BLR": chi2_blr,
                "data_flag": r1[16].strip(),
                "F151_Jy": F151,
                "log10_Pjet151": logP151,
                "log10_Pjet_1s": logPjet,
                "log10_Pjet_1s_err": logPjet_e,
                "log10_PB_1s": logPB,
                "log10_PB_1s_err": logPB_e,
                "log10_Pe_1s": logPe,
                "log10_Pe_1s_err": logPe_e,
                "log10_Pp_1s": logPp,
                "log10_Pp_1s_err": logPp_e,
                "log10_Pr_1s": logPr,
                "log10_Pr_1s_err": logPr_e,
                "log10_Pp_prime_1s": logPp_pr,
                "log10_Pp_prime_1s_err": logPp_pr_e,
                "eta_kang": eta_k,
                "eta_kang_err": eta_k_e,
            }
        )

    out_path = os.path.join(DATA_DIR, "kang2014_lsp30.csv")
    with open(out_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    print(f"Kang 2014: wrote {len(out_rows)} rows to {out_path}")
    print(f"  max |log10(PB+Pe+Pp) - log10(Pjet)| = {max_pjet_err:.4f} dex")
    n_pp = sum(1 for r in out_rows if not math.isnan(r["log10_Pp_prime_1s"]))
    print(f"  sources with finite P_p': {n_pp}/30")
    return out_path


def parse_rodrigues2024():
    with open(XROD_CSV, "r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 324, f"Expected 324 rows, got {len(rows)}"

    fermi_unique = set(r["Fermi Name"] for r in rows)
    cgrabs_unique = set(r["CGRABS Name"] for r in rows)
    assert len(cgrabs_unique) == 324, "CGRABS Name not unique!"

    field_map = [
        ("CGRABS Name", "cgrabs_name"),
        ("Association", "association"),
        ("Class", "blazar_class"),
        ("RA", "ra_deg"),
        ("dec", "dec_deg"),
        ("Redshift", "z"),
        ("Fermi-LAT Flux", "fermi_flux_cgs"),
        ("Disk Luminosity", "L_disk_cgs"),
        ("BLR Radius", "R_BLR_cm"),
        ("Black Hole Mass", "M_BH_Msun"),
        ("Blob Radius Best Fit", "R_blob_cm"),
        ("B-Field Best Fit", "B_G"),
        ("Bulk Lorentz Best Fit", "Gamma"),
        ("Dissipation Radius Best Fit", "R_diss_cm"),
        ("Electron Luminosity Best Fit", "Lp_e_inj_cgs"),
        ("Electron Min Lorentz Factor Best Fit", "gamma_e_min"),
        ("Electron Max Lorentz Factor Best Fit", "gamma_e_max"),
        ("Electron Spectral Index Best Fit", "alpha_e"),
        ("Proton Luminosity Best Fit", "Lp_p_inj_best_cgs"),
        ("Proton Luminosity Min", "Lp_p_inj_min_cgs"),
        ("Proton Luminosity Max", "Lp_p_inj_max_cgs"),
        ("Proton Max Lorentz Factor Best Fit", "gamma_p_max"),
        ("Proton Min Lorentz Factor Fixed", "gamma_p_min"),
        ("Proton Spectral Index Fixed", "alpha_p"),
        ("Muon Neutrino Flux Best Fit", "nu_mu_flux_best_cgs"),
        ("Muon Neutrino Flux Max", "nu_mu_flux_max_cgs"),
    ]
    out_rows = []
    for r in rows:
        item = {dst: r[src] for src, dst in field_map}
        out_rows.append(item)

    out_path = os.path.join(DATA_DIR, "rodrigues2024_324_clean.csv")
    with open(out_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=[dst for _, dst in field_map])
        w.writeheader()
        w.writerows(out_rows)

    cls_counts = Counter(r["blazar_class"] for r in out_rows)
    n_lp_best = sum(1 for r in out_rows if float(r["Lp_p_inj_best_cgs"]) > 0)
    n_lp_min = sum(1 for r in out_rows if float(r["Lp_p_inj_min_cgs"]) > 0)
    print(f"Rodrigues 2024: wrote {len(out_rows)} rows to {out_path}")
    print(f"  upstream corrupted Fermi Name unique values: {fermi_unique}")
    print(f"  classes: {dict(cls_counts)}")
    print(f"  Lp_best > 0: {n_lp_best}/324, Lp_min > 0 (1sigma non-leptonic): {n_lp_min}/324")
    return out_path, sorted(fermi_unique)


def main():
    p_kang = parse_kang2014()
    p_rod, fermi_bug = parse_rodrigues2024()

    prov = {
        "prepared_utc": "2026-12-26",
        "sources": {
            "kang2014": {
                "citation": "Kang, Chen & Wu (2014), ApJS 215, 5 (arXiv:1409.3233)",
                "url": "https://arxiv.org/html/1409.3233",
                "output_csv": os.path.basename(p_kang),
                "sha256": sha256_file(p_kang),
                "n_rows": 30,
                "notes": "Parsed directly from HTML Tables 1 & 2 (IR-torus one-zone fits). All P_k in Table 2 are ONE-SIDED (Eq. 2: pi R^2 Gamma^2 c U'_k), while P_jet^151 (Eq. 7) calibrates TWO-SIDED lobe power.",
            },
            "rodrigues2024": {
                "citation": "Rodrigues et al. (2024), A&A 681, A119 (arXiv:2307.13024)",
                "url": "https://raw.githubusercontent.com/xrod/lephad-blazars/bc3731f2a59ac58c68a82698c28df9b32e442ec0/model_parameters.csv",
                "git_commit": "bc3731f2a59ac58c68a82698c28df9b32e442ec0",
                "commit_date": "2024-07-15T11:12:43Z",
                "output_csv": os.path.basename(p_rod),
                "sha256": sha256_file(p_rod),
                "n_rows": 324,
                "upstream_bugs_flagged": [
                    f"Fermi Name column is identical across all 324 rows ({fermi_bug}); dropped and keyed on CGRABS Name (324 unique).",
                    "README states BLR Radius units are [erg/s] (typo for [cm]; values ~1e17 cm).",
                ],
            },
            "liodakis_cp": {
                "citations": [
                    "Liodakis, Blinov, Potter & Rieger (2022a), MNRASL (doi:10.1093/mnrasl/slab118, arXiv:2110.11434)",
                    "Liodakis et al. (2024), A&A Letters (arXiv:2311.03450)",
                ],
                "sources": {
                    "3C 279": {"mjd": 59316.519, "band": "R", "nu_obs_Hz": 4.68e14, "Pi_l": 0.3146, "Pi_l_err": 0.0042, "Pi_c_val": -0.0004, "Pi_c_err": 0.0030, "Pi_c_2sig": 0.0064, "Pi_c_3sig": 0.0094, "delta_lit": 18.3, "delta_lit_err": 1.9},
                    "PKS 1510-089": {"mjd": 59312.645, "band": "R", "nu_obs_Hz": 4.68e14, "Pi_l": 0.0707, "Pi_l_err": 0.0051, "Pi_c_val": -0.0052, "Pi_c_err": 0.0037, "Pi_c_2sig": 0.0126, "Pi_c_3sig": 0.0163, "delta_lit": 35.3, "delta_lit_err": 4.6},
                    "S4 0954+65": {"mjd": 59737.8737, "band": "z-SDSS", "nu_obs_Hz": 3.28e14, "Pi_l": 0.309, "Pi_l_err": 0.005, "Pi_c_val": 0.0, "Pi_c_err": None, "Pi_c_3sig": 0.00184, "delta_lit": 11.6, "delta_lit_ep": 11.1, "delta_lit_em": 5.5},
                },
            },
        },
    }
    prov_path = os.path.join(DATA_DIR, "provenance.json")
    with open(prov_path, "w", encoding="utf-8") as f:
        json.dump(prov, f, indent=2)
    print(f"Wrote provenance to {prov_path}")


if __name__ == "__main__":
    main()
