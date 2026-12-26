#!/usr/bin/env python3
"""Prepare clean offline datasets for PC-011259 (no Zenodo, zero external deps).

Inputs (from .tmp/pc011259/ and .tmp/papers/):
1. Fermi-LAT 4LAC-DR3 high-lat (3407) + low-lat FITS tables (FSSC, non-Zenodo).
2. Pierre Auger 19-year 3D dipole (arXiv:2408.05292, Table 1).
3. Pierre Auger energy spectrum >2.5 EeV (arXiv:2008.06486, Table VI).
4. Pierre Auger Xmax moments <Xmax>, sigma(Xmax) (arXiv:1409.4809, Table).
5. de Oliveira, Lang & Batista (2025, arXiv:2408.11624) Table 2 (26 nearby AGNs w/ Doppler D).
6. Rodrigues et al. (2024, arXiv:2307.13024) 324 blazars (Doppler delta=Gamma, keyed by RA/dec).
"""
import csv
import hashlib
import html
import json
import math
import os
import re
import struct
from collections import Counter

ROOT = os.path.dirname(os.path.abspath(__file__))
WS = os.path.abspath(os.path.join(ROOT, "..", ".."))
TMP = os.path.join(WS, ".tmp", "pc011259")
PAPERS = os.path.join(WS, ".tmp", "papers")
DATA = os.path.join(ROOT, "data")
os.makedirs(DATA, exist_ok=True)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(65536), b""):
            h.update(ch)
    return h.hexdigest()


def read_fits_bintable(path):
    """Minimal pure-Python FITS binary table reader (primary + 1st BINTABLE HDU)."""
    with open(path, "rb") as f:
        buf = f.read()

    def read_hdr(pos):
        cards = {}
        while True:
            blk = buf[pos : pos + 2880].decode("ascii", errors="replace")
            pos += 2880
            done = False
            for k in range(0, 2880, 80):
                card = blk[k : k + 80]
                key = card[:8].strip()
                if key == "END":
                    done = True
                    break
                if card[8:10] == "= ":
                    val = card[10:].split("/")[0].strip()
                    if val.startswith("'") and val.endswith("'"):
                        val = val[1:-1].strip()
                    cards[key] = val
            if done:
                break
        return cards, pos

    _, p1 = read_hdr(0)
    h1, p2 = read_hdr(p1)
    row_len = int(h1["NAXIS1"])
    nrows = int(h1["NAXIS2"])
    nfields = int(h1["TFIELDS"])
    fmt_parts = [">"]
    names = []
    for i in range(1, nfields + 1):
        names.append(h1[f"TTYPE{i}"])
        tf = h1[f"TFORM{i}"].strip()
        if tf.endswith("A"):
            cnt = int(tf[:-1]) if len(tf) > 1 else 1
            fmt_parts.append(f"{cnt}s")
        elif tf in ("E", "1E"):
            fmt_parts.append("f")
        elif tf in ("D", "1D"):
            fmt_parts.append("d")
        elif tf in ("I", "1I"):
            fmt_parts.append("h")
        elif tf in ("J", "1J"):
            fmt_parts.append("i")
        elif tf in ("L", "1L"):
            fmt_parts.append("?")
        else:
            raise ValueError(f"Unsupported FITS TFORM {tf} for {names[-1]}")
    st = struct.Struct("".join(fmt_parts))
    assert st.size == row_len, f"Size mismatch {st.size} != {row_len}"

    rows = []
    for r in range(nrows):
        vals = st.unpack_from(buf, p2 + r * row_len)
        item = {}
        for k, v in zip(names, vals):
            if isinstance(v, bytes):
                v = v.replace(b"\x00", b"").decode("ascii", errors="replace").replace("\n", " ").replace("\r", " ").strip()
            item[k] = v
        rows.append(item)
    return rows


def ang_sep_deg(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    c = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))


def parse_2408_doppler():
    with open(os.path.join(PAPERS, "full_2408.11624.html"), "r", encoding="utf-8") as f:
        t = f.read()
    tabs = re.findall(r"<table[^>]*>.*?</table>", t, re.S)
    rows = []
    for tr in re.findall(r"<tr[^>]*>(.*?)</tr>", tabs[11], re.S)[1:]:
        cells = [
            html.unescape(
                re.sub(
                    r"\s+",
                    " ",
                    re.sub(
                        r"<[^>]+>",
                        "",
                        re.sub(r'<math[^>]*alttext="([^"]*)"[^>]*>.*?</math>', r"\1", c, flags=re.S),
                    ),
                )
            ).strip()
            for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", tr, re.S)
        ]
        m = re.match(r"\(\s*([0-9.-]+)\s*,\s*([0-9.-]+)\s*\)", cells[2])
        ra, dec = float(m.group(1)), float(m.group(2))
        rows.append(
            {
                "name": cells[0],
                "class": cells[1],
                "ra_deg": ra,
                "dec_deg": dec,
                "dist_Mpc": float(cells[3]),
                "F_3fgl_1e11": float(cells[4]),
                "F_3fhl_1e12": float(cells[5]),
                "doppler": float(cells[6]),
                "ref": cells[7],
            }
        )
    return rows


def build_4lac():
    rh = read_fits_bintable(os.path.join(TMP, "table-4LAC-DR3-h.fits"))
    rl = read_fits_bintable(os.path.join(TMP, "table-4LAC-DR3-l.fits"))
    all_rows = rh + rl

    # Load Doppler priors from 2408.11624 (26 nearby AGNs) + Rodrigues 2024 (324 blazars)
    dop24 = parse_2408_doppler()
    rod_path = os.path.join(ROOT, "..", "PC-011257", "data", "rodrigues2024_324_clean.csv")
    rod_rows = []
    if os.path.exists(rod_path):
        with open(rod_path) as f:
            for r in csv.DictReader(f):
                rod_rows.append((float(r["ra_deg"]), float(r["dec_deg"]), float(r["Gamma"]), r["association"]))

    # Save Doppler reference table
    with open(os.path.join(DATA, "doppler_2408_table2.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(dop24[0].keys()))
        w.writeheader()
        w.writerows(dop24)

    # Deduplicate by Source_Name (just in case)
    seen = set()
    out = []
    n_dop_24 = 0
    n_dop_rod = 0
    for r in all_rows:
        sn = r["Source_Name"]
        if sn in seen:
            continue
        seen.add(sn)
        ra = float(r["RAJ2000"])
        dec = float(r["DEJ2000"])
        glon = float(r["GLON"])
        glat = float(r["GLAT"])
        eflux = float(r["Energy_Flux100"])
        z = float(r["Redshift"])
        cls = r["CLASS"].strip()
        sed = r["SED_class"].strip()
        if not (math.isfinite(eflux) and eflux > 0.0):
            continue
        # Match Doppler factor (prefer 2408.11624 within 0.25 deg, else Rodrigues 2024 within 0.25 deg)
        D_val = math.nan
        D_src = ""
        best_sep = 0.25
        for d in dop24:
            s = ang_sep_deg(ra, dec, d["ra_deg"], d["dec_deg"])
            if s < best_sep:
                best_sep = s
                D_val = d["doppler"]
                D_src = "2408.11624"
        if not math.isfinite(D_val):
            best_sep = 0.25
            for rra, rdec, rG, _ in rod_rows:
                s = ang_sep_deg(ra, dec, rra, rdec)
                if s < best_sep:
                    best_sep = s
                    D_val = rG
                    D_src = "Rod2024"
        if D_src == "2408.11624":
            n_dop_24 += 1
        elif D_src == "Rod2024":
            n_dop_rod += 1

        # Group into physically clean AGN classes:
        #   BLL (aligned BL Lac), FSRQ (aligned FSRQ), RDG (misaligned radio galaxy!),
        #   BCU (unclassified blazar candidate), OTHER (NLSY1, SSRQ, CSS, AGN, sey, ...)
        cu = cls.upper()
        if cu == "BLL":
            grp = "BLL"
        elif cu == "FSRQ":
            grp = "FSRQ"
        elif cu == "RDG":
            grp = "RDG"
        elif cu == "BCU":
            grp = "BCU"
        else:
            grp = "OTHER"

        # Retain all sources with valid z > 0 (for propagation) AND save z-missing count
        out.append(
            {
                "source_name": sn,
                "assoc1": r["ASSOC1"].strip(),
                "cls_raw": cls,
                "grp": grp,
                "sed_class": sed,
                "ra_deg": round(ra, 4),
                "dec_deg": round(dec, 4),
                "glon_deg": round(glon, 4),
                "glat_deg": round(glat, 4),
                "z": round(z, 5) if (math.isfinite(z) and z > 0) else math.nan,
                "energy_flux_100": eflux,
                "doppler": round(D_val, 3) if math.isfinite(D_val) else math.nan,
                "doppler_src": D_src,
                "high_lat": 1 if abs(glat) >= 10.0 else 0,
            }
        )

    out_path = os.path.join(DATA, "4lac_dr3_clean.csv")
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys()), escapechar="\\")
        w.writeheader()
        w.writerows(out)

    z_valid = [r for r in out if math.isfinite(r["z"])]
    print(f"4LAC-DR3: high={len(rh)}, low={len(rl)}, valid_flux={len(out)}, valid_z={len(z_valid)}")
    print("  All valid_z groups:", dict(Counter(r["grp"] for r in z_valid)))
    print("  High-lat (|b|>=10) valid_z groups:", dict(Counter(r["grp"] for r in z_valid if r["high_lat"])))
    print(f"  Doppler matched: 2408.11624={n_dop_24}, Rod2024={n_dop_rod}")
    # Check nearest RDG and BLL sources (z < 0.05)
    near_rdg = sorted([r for r in z_valid if r["grp"] == "RDG" and r["z"] < 0.04], key=lambda x: -x["energy_flux_100"])[:6]
    near_bll = sorted([r for r in z_valid if r["grp"] == "BLL" and r["z"] < 0.06], key=lambda x: -x["energy_flux_100"])[:6]
    print("  Brightest nearby RDGs (z<0.04):", [(x["assoc1"], x["z"], f"{x['energy_flux_100']:.2e}", x["doppler"]) for x in near_rdg])
    print("  Brightest nearby BLLs (z<0.06):", [(x["assoc1"], x["z"], f"{x['energy_flux_100']:.2e}", x["doppler"]) for x in near_bll])
    return len(out), len(z_valid)


def parse_auger_tables():
    # 1. Dipole (2408.05292 Table 1, tab 11) — already visually verified above!
    dipole = [
        {"bin": "4-8", "E_lo": 4.0, "E_hi": 8.0, "N": 118722, "d_perp": 1.0, "d_perp_ep": 0.6, "d_perp_em": 0.4, "d_z": -1.3, "d_z_e": 0.8, "d": 1.7, "d_ep": 0.8, "d_em": 0.5, "ra": 92.0, "ra_e": 28.0, "dec": -52.0, "dec_ep": 21.0, "dec_em": 19.0},
        {"bin": "8-16", "E_lo": 8.0, "E_hi": 16.0, "N": 36658, "d_perp": 5.7, "d_perp_ep": 1.0, "d_perp_em": 0.9, "d_z": -3.1, "d_z_e": 1.4, "d": 6.5, "d_ep": 1.2, "d_em": 0.9, "ra": 93.0, "ra_e": 9.0, "dec": -29.0, "dec_ep": 11.0, "dec_em": 12.0},
        {"bin": "16-32", "E_lo": 16.0, "E_hi": 32.0, "N": 10282, "d_perp": 5.9, "d_perp_ep": 2.0, "d_perp_em": 1.8, "d_z": -7.0, "d_z_e": 3.0, "d": 9.4, "d_ep": 2.6, "d_em": 1.9, "ra": 93.0, "ra_e": 16.0, "dec": -51.0, "dec_ep": 13.0, "dec_em": 13.0},
        {"bin": ">=32", "E_lo": 32.0, "E_hi": 100.0, "N": 2738, "d_perp": 11.0, "d_perp_ep": 4.0, "d_perp_em": 3.0, "d_z": -13.0, "d_z_e": 5.0, "d": 17.0, "d_ep": 5.0, "d_em": 4.0, "ra": 144.0, "ra_e": 18.0, "dec": -51.0, "dec_ep": 14.0, "dec_em": 14.0},
        {"bin": ">=8", "E_lo": 8.0, "E_hi": 100.0, "N": 49678, "d_perp": 5.8, "d_perp_ep": 0.9, "d_perp_em": 0.8, "d_z": -4.5, "d_z_e": 1.2, "d": 7.4, "d_ep": 1.0, "d_em": 0.8, "ra": 97.0, "ra_e": 8.0, "dec": -38.0, "dec_ep": 9.0, "dec_em": 9.0},
    ]
    with open(os.path.join(DATA, "auger_dipole_2408_05292.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(dipole[0].keys()))
        w.writeheader()
        w.writerows(dipole)

    # 2. Spectrum (2008.06486 tab 34) — parse programmatically
    with open(os.path.join(TMP, "full_2008.06486.html"), "r", encoding="utf-8") as f:
        t = f.read()
    tabs = re.findall(r"<table[^>]*>.*?</table>", t, re.S)
    spec_rows = []
    for tr in re.findall(r"<tr[^>]*>(.*?)</tr>", tabs[34], re.S)[2:]:
        cells = [
            html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", re.sub(r'<math[^>]*alttext="([^"]*)"[^>]*>.*?</math>', r"\1", c, flags=re.S)))).strip()
            for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", tr, re.S)
        ]
        logE = float(cells[0])
        N_ev = int(cells[1])
        N_corr = int(cells[2])
        js = cells[3].replace("\\penalty\\", "").replace("\\left(", "").replace("\\right)", "").replace("{\\times}", "x").replace(" ", "")
        if js.startswith("<"):
            m = re.match(r"<([0-9.]+)x10\^\{([+-]?[0-9]+)\}", js)
            ul = float(m.group(1)) * (10.0 ** int(m.group(2)))
            spec_rows.append({"log10_E_eV": logE, "N": N_ev, "N_corr": N_corr, "J": math.nan, "sigma_p": math.nan, "sigma_m": math.nan, "upper_limit": ul})
        else:
            m = re.match(r"([0-9.]+)\^\{\+?([0-9.]+)\}_\{-?([0-9.]+)\}x10\^\{([+-]?[0-9]+)\}", js)
            sc = 10.0 ** int(m.group(4))
            spec_rows.append({"log10_E_eV": logE, "N": N_ev, "N_corr": N_corr, "J": float(m.group(1)) * sc, "sigma_p": float(m.group(2)) * sc, "sigma_m": float(m.group(3)) * sc, "upper_limit": math.nan})
    with open(os.path.join(DATA, "auger_spectrum_2008_06486.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(spec_rows[0].keys()))
        w.writeheader()
        w.writerows(spec_rows)
    print(f"Auger spectrum: {len(spec_rows)} bins (logE {spec_rows[0]['log10_E_eV']}..{spec_rows[-1]['log10_E_eV']})")

    # 3. Xmax moments (1409.4809 tab 24) — dump & parse
    with open(os.path.join(TMP, "full_1409.4809.html"), "r", encoding="utf-8") as f:
        tx = f.read()
    tabsx = re.findall(r"<table[^>]*>.*?</table>", tx, re.S)
    print("=== Auger Xmax (1409.4809 tab 24) raw ===")
    xmax_raw = []
    for tr in re.findall(r"<tr[^>]*>(.*?)</tr>", tabsx[24], re.S):
        cells = [
            html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", re.sub(r'<math[^>]*alttext="([^"]*)"[^>]*>.*?</math>', r"\1", c, flags=re.S)))).strip()
            for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", tr, re.S)
        ]
        xmax_raw.append(cells)
        print("  ", " | ".join(cells))

    # Parse numeric rows (>= 18.4, or all 18 rows starting at 17.8)
    xmax_rows = []
    for cells in xmax_raw:
        if len(cells) >= 5 and re.match(r"^\[[0-9.]+", cells[0]):
            lgE = float(re.sub(r"[^0-9.]", "", cells[1]))
            N_ev = int(re.sub(r"[^0-9]", "", cells[2]))
            def p3(s):
                s2 = s.replace("\\pm", "±").replace("\\phantom{1}", "").replace("\\penalty\\", "").replace(" ", "")
                m = re.match(r"([0-9.]+)±([0-9.]+)\^\{\+?([0-9.]+)\}_\{-?([0-9.]+)\}", s2)
                if m:
                    return float(m.group(1)), float(m.group(2)), float(m.group(3)), float(m.group(4))
                m2 = re.match(r"([0-9.]+)±([0-9.]+)±([0-9.]+)", s2)
                if m2:
                    return float(m2.group(1)), float(m2.group(2)), float(m2.group(3)), float(m2.group(3))
                raise ValueError(f"Cannot parse Xmax cell: {s2!r}")
            try:
                xm, xm_st, xm_sp, xm_sm = p3(cells[3])
                xs, xs_st, xs_sp, xs_sm = p3(cells[4])
                xmax_rows.append({"mean_log10_E": lgE, "N": N_ev, "Xmax_mean": xm, "Xmax_stat": xm_st, "Xmax_sys_p": xm_sp, "Xmax_sys_m": xm_sm, "Xmax_sig": xs, "sig_stat": xs_st, "sig_sys_p": xs_sp, "sig_sys_m": xs_sm})
            except Exception as e:
                print("  PARSE WARN:", e)
    if xmax_rows:
        with open(os.path.join(DATA, "auger_xmax_1409_4809.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(xmax_rows[0].keys()))
            w.writeheader()
            w.writerows(xmax_rows)
        print(f"Auger Xmax: wrote {len(xmax_rows)} bins")

    # 4. SBGs (from 2608.23107 Table 2 / Auger 2305.16693 radio-continuum weights)
    sbgs = [
        {"name": "M82", "ra_deg": 148.97, "dec_deg": 69.68, "dist_Mpc": 3.61, "weight_pct": 18.6},
        {"name": "NGC 253", "ra_deg": 11.89, "dec_deg": -25.29, "dist_Mpc": 3.70, "weight_pct": 13.6},
        {"name": "NGC 4945", "ra_deg": 196.37, "dec_deg": -49.47, "dist_Mpc": 3.47, "weight_pct": 16.0},
        {"name": "M83", "ra_deg": 204.25, "dec_deg": -29.87, "dist_Mpc": 4.90, "weight_pct": 6.3},
    ]
    with open(os.path.join(DATA, "sbg_top4.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sbgs[0].keys()))
        w.writeheader()
        w.writerows(sbgs)


def main():
    n_tot, n_z = build_4lac()
    parse_auger_tables()
    prov = {
        "prepared_utc": "2026-12-26",
        "sources": {
            "4lac_dr3": {"url_h": "https://fermi.gsfc.nasa.gov/ssc/data/access/lat/4LACDR3/table-4LAC-DR3-h.fits", "url_l": "https://fermi.gsfc.nasa.gov/ssc/data/access/lat/4LACDR3/table-4LAC-DR3-l.fits", "n_valid_flux": n_tot, "n_valid_z": n_z},
            "auger_dipole": {"citation": "Pierre Auger Collaboration (2024), ApJ 976, 48 (arXiv:2408.05292), Table 1"},
            "auger_spectrum": {"citation": "Pierre Auger Collaboration (2020), PRD 102, 062005 (arXiv:2008.06486), Table VI"},
            "auger_xmax": {"citation": "Pierre Auger Collaboration (2014), PRD 90, 122005 (arXiv:1409.4809)"},
            "doppler_2408": {"citation": "de Oliveira, Lang & Batista (2025), ApJ (arXiv:2408.11624), Table 2"},
            "uf23_gmf": {"repo": "https://github.com/MichaelUnger/GalacticMagneticFieldUF23", "citation": "Unger & Farrar (2024), ApJ (arXiv:2311.12120)"},
        },
        "files_sha256": {fn: sha256_file(os.path.join(DATA, fn)) for fn in sorted(os.listdir(DATA)) if fn.endswith(".csv")},
    }
    with open(os.path.join(DATA, "provenance.json"), "w") as f:
        json.dump(prov, f, indent=2)
    print("Wrote data/provenance.json")


if __name__ == "__main__":
    main()
