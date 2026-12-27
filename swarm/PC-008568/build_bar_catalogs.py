#!/usr/bin/env python3
"""
Parse and verify all five public IFU Tremaine-Weinberg observational bar catalogs
for PC-008568 directly from primary VizieR / GitHub / arXiv LaTeX sources in
./.tmp/PC-008568/ and write clean CSV tables to submission/PC-008568/data/.

Catalogs built:
  1. geron23.csv  - Geron et al. (2023), MNRAS 521, 1775 (VizieR J/MNRAS/521/1775, N=225 MaNGA)
  2. garma22.csv  - Garma-Oehmichen et al. (2022), MNRAS 517, 5660 (GitHub Appendix_Table.csv, N=97 MaNGA MWAs)
  3. guo19.csv    - Guo et al. (2019), MNRAS 482, 1733 (arXiv:1810.03257 TeX Tables 1-4, N=53 unique MaNGA)
  4. garma20.csv  - Garma-Oehmichen et al. (2020), MNRAS 491, 3655 (arXiv:1911.00090 TeX Tables 1-4, N=18: 15 MaNGA + 3 CALIFA)
  5. cuomo20.csv  - Cuomo et al. (2020), A&A 641, A111 (arXiv:2003.07455 TeX Tables A.1-A.3, N=104 Lit+CALIFA+MaNGA)
"""
import csv
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TMP = ROOT / ".tmp" / "PC-008568"
DATA_OUT = Path(__file__).resolve().parent / "data"
DATA_OUT.mkdir(parents=True, exist_ok=True)


def parse_asym(s):
    """Parse LaTeX numbers like '4.70$^{+0.69}_{-0.63}$', '$7.01\\pm0.47$', or '1.43' -> (val, err_lo, err_hi)."""
    s = s.strip().replace("$", "").replace("\\,", "").replace("~", "").replace(" ", "")
    s = s.replace("\\pm", "±").replace("{", "").replace("}", "")
    if not s or s in ("...", "-", "--", "---", "\\dots"):
        return (float("nan"), float("nan"), float("nan"))
    # val^+hi_-lo or val_-lo^+hi
    m = re.match(r"^([+-]?\d+\.?\d*)\^\+?([\d.]+)_-?([\d.]+)$", s)
    if m:
        return (float(m.group(1)), float(m.group(3)), float(m.group(2)))
    m = re.match(r"^([+-]?\d+\.?\d*)_-?([\d.]+)\^\+?([\d.]+)$", s)
    if m:
        return (float(m.group(1)), float(m.group(2)), float(m.group(3)))
    m = re.match(r"^([+-]?\d+\.?\d*)±([\d.]+)$", s)
    if m:
        e = float(m.group(2))
        return (float(m.group(1)), e, e)
    m = re.match(r"^([+-]?\d+\.?\d*)$", s)
    if m:
        return (float(m.group(1)), float("nan"), float("nan"))
    return (float("nan"), float("nan"), float("nan"))


def write_csv(path, rows):
    fields = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows):3d} rows -> {path.name}")


def parse_geron23():
    def load_tsv(p):
        lines = [l for l in p.read_text(errors="replace").splitlines() if l and not l.startswith("#")]
        hdr = [h.strip() for h in lines[0].split("\t")]
        return [dict(zip(hdr, [x.strip() for x in l.split("\t")])) for l in lines[3:]]

    t1 = {r["MANGA"]: r for r in load_tsv(TMP / "data" / "geron23_table1.tsv")}
    t3 = load_tsv(TMP / "data" / "geron23_table3.tsv")
    rows = []
    for r in t3:
        gid = r["MANGA"]
        m1 = t1[gid]
        def fl(d, k):
            try:
                return float(d[k])
            except Exception:
                return float("nan")
        # In Geron+23 VizieR table3, e_* and E_* are the 16th and 84th percentile VALUES (not deltas!)
        om = fl(r, "Omph"); om_p16 = fl(r, "e_Omph"); om_p84 = fl(r, "E_Omph")
        rcr = fl(r, "Rcrph"); rcr_p16 = fl(r, "e_Rcrph"); rcr_p84 = fl(r, "E_Rcrph")
        R = fl(r, "R"); R_p16 = fl(r, "e_R"); R_p84 = fl(r, "E_R")
        rbar_kpc = fl(m1, "Rbardp"); erbar_kpc = fl(m1, "e_Rbardp")
        rbar_as = fl(m1, "Rbar"); erbar_as = fl(m1, "e_Rbar")
        vc_impl = om * rcr if (math.isfinite(om) and math.isfinite(rcr)) else float("nan")
        rows.append(dict(
            manga_id=gid,
            bar_type=m1["BarType"],
            z=fl(m1, "z"),
            inc_deg=fl(m1, "i"), e_inc_deg=fl(m1, "e_i"),
            pa_disc_deg=fl(m1, "PA"), e_pa_disc_deg=fl(m1, "e_PA"),
            pa_bar_deg=fl(m1, "PAbar"), e_pa_bar_deg=fl(m1, "e_PAbar"),
            Rbar_as=rbar_as, e_Rbar_as=erbar_as,
            Rbar_kpc=rbar_kpc, e_Rbar_kpc=erbar_kpc,
            Om_kms_kpc=om, e_Om_lo=om - om_p16, e_Om_hi=om_p84 - om,
            Rcr_kpc=rcr, e_Rcr_lo=rcr - rcr_p16, e_Rcr_hi=rcr_p84 - rcr,
            Vc_impl_kms=vc_impl,
            R=R, e_R_lo=R - R_p16, e_R_hi=R_p84 - R,
            Om_as=fl(r, "Om"), Rcr_as=fl(r, "Rcr"),
        ))
    assert len(rows) == 225, f"Expected 225 Geron+23 rows, got {len(rows)}"
    return rows


def parse_garma22():
    """
    Parse Garma-Oehmichen et al. (2022) GitHub table (97 MaNGA MWAs).
    NOTE: *_low / *_upp and inc_w_em / inc_w_ep are 16th/84th PERCENTILE VALUES,
    not error deltas! Convert cleanly to positive lower/upper 1-sigma error bars.
    """
    rows = []
    with open(TMP / "data" / "garma22_appendix.csv", newline="") as f:
        for r in csv.DictReader(f):
            def fl(k):
                try:
                    return float(r[k])
                except Exception:
                    return float("nan")
            inc = fl("inc_w")
            rb = fl("bar_med"); om = fl("om_med"); cr = fl("cr_med"); R = fl("R_med")
            rows.append(dict(
                manga_id=r["Gal"].strip(),
                log_mstar=fl("nsa_mstar"),
                sersic_n=fl("nsa_sersic_n"),
                v_over_sigma=fl("rat_vel_sigma"),
                inc_deg=inc, e_inc_lo=inc - fl("inc_w_em"), e_inc_hi=fl("inc_w_ep") - inc,
                pa_disc_deg=fl("pa_w"), e_pa_disc_deg=fl("pa_w_sigma"),
                pa_ph_deg=fl("paph"), pa_kn_deg=fl("pakn"), pa_mod_deg=fl("pamod"),
                pa_bar_deg=fl("bar_pa"), e_pa_bar_deg=fl("bar_pa_e"),
                Vc_flat_kms=fl("vc_flat"), e_Vc_flat_kms=fl("vc_flat_err"),
                Vc_impl_kms=om * cr,
                Rbar_as=fl("bar_dep"), e_Rbar_as=fl("bar_dep_e"),
                Rbar_kpc=rb, e_Rbar_lo=rb - fl("bar_low"), e_Rbar_hi=fl("bar_upp") - rb,
                Om_kms_kpc=om, e_Om_lo=om - fl("om_low"), e_Om_hi=fl("om_upp") - om,
                Rcr_kpc=cr, e_Rcr_lo=cr - fl("cr_low"), e_Rcr_hi=fl("cr_upp") - cr,
                R=R, e_R_lo=R - fl("R_low"), e_R_hi=fl("R_upp") - R,
            ))
    assert len(rows) == 97, f"Expected 97 Garma+22 rows, got {len(rows)}"
    return rows


def parse_guo19():
    tex = (TMP / "tex" / "1810" / "op_180504.tex").read_text(errors="replace")
    # Extract the 4 tables: Table 1 (props), Table 2 (geom/bar lengths), Table 3 (phot PA), Table 4 (kin PA)
    tabs = []
    for m in re.finditer(r"\\begin\{tabular\}", tex):
        e = tex.find("\\end{tabular}", m.start())
        blk = tex[m.start():e]
        if "7495-12704" in blk:
            tabs.append(blk)
    assert len(tabs) == 4, f"Expected 4 Guo+19 data tables, found {len(tabs)}"

    def rows_from_tab(blk):
        out = {}
        for line in blk.splitlines():
            ls = line.strip()
            if re.match(r"^\d{4,5}-\d{4,5}\s*&", ls):
                parts = [p.strip().replace("\\\\", "") for p in ls.split("&")]
                gid = parts[0].strip()
                # Note Guo+19 had 2 duplicate galaxy pairs in 53 rows; keep first occurrence per Plate-IFU
                if gid not in out:
                    out[gid] = parts
        return out

    t1, t2, t3, t4 = [rows_from_tab(b) for b in tabs]
    # Angular diameter scale kpc/arcsec from flat LCDM H0=70, Om=0.3 (matching Guo+19 / Cuomo+20)
    def kpc_per_as(z):
        # Simpson integration for comoving distance d_C = (c/H0) int_0^z dz'/sqrt(0.3*(1+z')^3+0.7)
        c_H0_mpc = 299792.458 / 70.0
        n = 100
        dz = z / n
        s = 0.0
        for k in range(n + 1):
            zk = k * dz
            w = 1 if (k == 0 or k == n) else (4 if k % 2 == 1 else 2)
            s += w / math.sqrt(0.3 * (1.0 + zk) ** 3 + 0.7)
        dc_mpc = c_H0_mpc * (dz / 3.0) * s
        da_mpc = dc_mpc / (1.0 + z)
        return da_mpc * 1000.0 * math.pi / (180.0 * 3600.0)

    rows = []
    for gid in t1:
        if gid not in t2 or gid not in t3 or gid not in t4:
            continue
        p1, p2, p3, p4 = t1[gid], t2[gid], t3[gid], t4[gid]
        z = float(p1[6])
        scale = kpc_per_as(z)
        vc_jam = float(p1[7])
        inc, e_inc, _ = parse_asym(p2[1])
        pa_ph, _, _ = parse_asym(p2[2])
        pa_kn, _, _ = parse_asym(p2[3])
        pa_bar, _, _ = parse_asym(p2[4])
        ab_e = float(p2[5]); ab_pa = float(p2[6]); ab_f = float(p2[7])
        ab, e_ab_lo, e_ab_hi = parse_asym(p2[8])
        A2 = float(p2[9])

        def extract_tw(parts):
            omsi, e_omsi_lo, e_omsi_hi = parse_asym(parts[1])
            rcr_as, e_rcr_lo, e_rcr_hi = parse_asym(parts[2])
            R, e_R_lo, e_R_hi = parse_asym(parts[3])
            omsi_m, e_omsi_m_lo, e_omsi_m_hi = parse_asym(parts[4])
            rcr_m_as, e_rcr_m_lo, e_rcr_m_hi = parse_asym(parts[5])
            Rm, e_Rm_lo, e_Rm_hi = parse_asym(parts[6])
            si = math.sin(math.radians(inc))
            # Convert |Omega * sin i| [km/s/arcsec] -> Omega [km/s/kpc] = |Omega*sin i| / (sin i * scale)
            om_l = abs(omsi) / (si * scale)
            om_m = abs(omsi_m) / (si * scale)
            return dict(
                om_l=om_l, e_om_l_lo=e_omsi_lo / (si * scale), e_om_l_hi=e_omsi_hi / (si * scale),
                rcr_l_kpc=rcr_as * scale, e_rcr_l_lo=e_rcr_lo * scale, e_rcr_l_hi=e_rcr_hi * scale,
                R_l=R, e_R_l_lo=e_R_lo, e_R_l_hi=e_R_hi,
                om_m=om_m, e_om_m_lo=e_omsi_m_lo / (si * scale), e_om_m_hi=e_omsi_m_hi / (si * scale),
                rcr_m_kpc=rcr_m_as * scale, e_rcr_m_lo=e_rcr_m_lo * scale, e_rcr_m_hi=e_rcr_m_hi * scale,
                R_m=Rm, e_R_m_lo=e_Rm_lo, e_R_m_hi=e_Rm_hi,
            )

        ph = extract_tw(p3)
        kn = extract_tw(p4)
        rows.append(dict(
            manga_id=gid, morph=p1[3], z=z, kpc_per_as=round(scale, 5),
            Mr=float(p1[5]), Vc_jam_kms=vc_jam, f_dm_Re=float(p1[8]),
            inc_deg=inc, pa_ph_deg=pa_ph, pa_kn_deg=pa_kn, pa_bar_deg=pa_bar,
            ab_ell_kpc=ab_e * scale, ab_pa_kpc=ab_pa * scale, ab_fourier_kpc=ab_f * scale,
            Rbar_kpc=ab * scale, e_Rbar_lo=e_ab_lo * scale, e_Rbar_hi=e_ab_hi * scale,
            A2=A2,
            Om_ph_l=ph["om_l"], e_Om_ph_l_lo=ph["e_om_l_lo"], e_Om_ph_l_hi=ph["e_om_l_hi"],
            Rcr_ph_l=ph["rcr_l_kpc"], e_Rcr_ph_l_lo=ph["e_rcr_l_lo"], e_Rcr_ph_l_hi=ph["e_rcr_l_hi"],
            R_ph_l=ph["R_l"], e_R_ph_l_lo=ph["e_R_l_lo"], e_R_ph_l_hi=ph["e_R_l_hi"],
            Om_ph_m=ph["om_m"], Rcr_ph_m=ph["rcr_m_kpc"], R_ph_m=ph["R_m"],
            Om_kn_l=kn["om_l"], Rcr_kn_l=kn["rcr_l_kpc"], R_kn_l=kn["R_l"],
            Om_kn_m=kn["om_m"], Rcr_kn_m=kn["rcr_m_kpc"], R_kn_m=kn["R_m"],
        ))
    print(f"Guo+19 parsed {len(rows)} unique MaNGA Plate-IFUs")
    return rows


def parse_garma20():
    p_data = (TMP / "tex" / "1911" / "Data.tex").read_text(errors="replace")
    p_param = (TMP / "tex" / "1911" / "Parameters.tex").read_text(errors="replace")
    p_err = (TMP / "tex" / "1911" / "Errors.tex").read_text(errors="replace")

    def norm_key(gid):
        return re.sub(r"\s+", "", gid.strip())

    def extract_rows(txt, marker):
        i = txt.find(marker)
        assert i >= 0, marker
        j = txt.find("\\end{tabular}", i)
        out = {}
        for line in txt[i:j].splitlines():
            ls = line.strip()
            if ls.startswith(("manga-", "NGC", "IC", "UGC", "MCG", "PGC")):
                parts = [p.strip().replace("\\\\", "") for p in ls.split("&")]
                out[norm_key(parts[0])] = parts
        return out

    def extract_paren_float(s):
        m = re.search(r"\(([0-9.]+)\)", s)
        return float(m.group(1)) if m else float("nan")

    d_map = extract_rows(p_data, "Stellar Mass")
    p_map = extract_rows(p_param, "V_{flat}")
    e1_map = extract_rows(p_err, "\\delta \\Omega_C")
    e2_map = extract_rows(p_err, "P(Slow)")

    rows = []
    for k in e2_map:
        if k not in p_map or k not in e1_map:
            continue
        pm, e1, e2 = p_map[k], e1_map[k], e2_map[k]
        dm = d_map.get(k, None)
        gid_display = pm[0].strip()
        inc, _, _ = parse_asym(pm[1])
        pa_ph, _, _ = parse_asym(pm[2])
        pa_kn, _, _ = parse_asym(pm[3])
        pa_bar, _, _ = parse_asym(pm[4])
        rb1_kpc, _, _ = parse_asym(pm[7])
        rb2_kpc, _, _ = parse_asym(pm[8])
        vflat, e_vf_lo, e_vf_hi = parse_asym(pm[9])
        om, e_om_lo, e_om_hi = parse_asym(e1[1])
        f_c = extract_paren_float(e1[2])
        f_pa = extract_paren_float(e1[3])
        f_len = extract_paren_float(e1[4])
        rcr, e_rcr_lo, e_rcr_hi = parse_asym(e2[1])
        R, e_R_lo, e_R_hi = parse_asym(e2[2])
        rbar_kpc = 0.5 * (rb1_kpc + rb2_kpc)
        is_manga = gid_display.startswith("manga-")
        clean_id = gid_display.replace("manga-", "") if is_manga else ""
        rows.append(dict(
            galaxy=gid_display, manga_id=clean_id,
            survey="MaNGA" if is_manga else "CALIFA",
            log_mstar=float(dm[6]) if dm else float("nan"),
            inc_deg=inc, pa_ph_deg=pa_ph, pa_kn_deg=pa_kn, pa_bar_deg=pa_bar,
            Rbar1_kpc=rb1_kpc, Rbar2_kpc=rb2_kpc, Rbar_kpc=rbar_kpc,
            Vc_flat_kms=vflat, Vc_impl_kms=om * rcr,
            Om_kms_kpc=om, e_Om_lo=e_om_lo, e_Om_hi=e_om_hi,
            frac_err_C=f_c, frac_err_PA=f_pa, frac_err_Len=f_len,
            Rcr_kpc=rcr, e_Rcr_lo=e_rcr_lo, e_Rcr_hi=e_rcr_hi,
            R=R, e_R_lo=e_R_lo, e_R_hi=e_R_hi,
        ))
    assert len(rows) == 18, f"Expected 18 Garma+20 rows (15 MaNGA + 3 CALIFA), got {len(rows)}"
    print(f"Garma+20 parsed {len(rows)} galaxies (MaNGA={sum(r['survey']=='MaNGA' for r in rows)}, CALIFA={sum(r['survey']=='CALIFA' for r in rows)})")
    return rows


def parse_cuomo20():
    tex = (TMP / "tex" / "2003" / "bar_properties.tex").read_text(errors="replace")
    rows = []
    for subsample, lbl in [("Literature", "tab:sample_literature"), ("CALIFA", "tab:sample_califa"), ("MaNGA", "tab:sample_manga")]:
        i = tex.find("\\label{" + lbl + "}")
        assert i >= 0, lbl
        # Some use longtable, some tabular
        end_tag = "\\end{longtable}" if "longtable" in tex[max(0, i - 400):i + 200] else "\\end{tabular}"
        j = tex.find(end_tag, i)
        blk = tex[i:j]
        for line in blk.splitlines():
            ls = line.strip()
            if ls.startswith(("%", "\\", "(1)", "Galaxy", "&")):
                continue
            if "&" not in ls:
                continue
            parts = [p.strip().replace("\\\\", "") for p in ls.split("&")]
            if len(parts) < 11:
                continue
            gal = parts[0].replace("~", " ").strip()
            if not gal or gal.startswith(("(", "Galaxy")):
                continue
            z = float(parts[2].replace("$", "").strip())
            mr = float(parts[3].replace("$", "").replace("−", "-").strip())
            rbar, e_rb_lo, e_rb_hi = parse_asym(parts[4])
            sbar, _, _ = parse_asym(parts[5])
            om, e_om_lo, e_om_hi = parse_asym(parts[6])
            rcr, e_rcr_lo, e_rcr_hi = parse_asym(parts[7])
            R, e_R_lo, e_R_hi = parse_asym(parts[8])
            final_col = parts[-1].lower()
            in_final = 1 if "yes" in final_col else 0
            # Check for ref column (12 cols in Lit & MaNGA, 11 in CALIFA)
            ref = parts[10].strip() if len(parts) >= 12 else ("Aguerri+15/Cuomo+19")
            rows.append(dict(
                galaxy=gal,
                manga_id=gal if subsample == "MaNGA" else "",
                subsample=subsample,
                morph=parts[1],
                z=z, Mr=mr,
                Rbar_kpc=rbar, e_Rbar_lo=e_rb_lo, e_Rbar_hi=e_rb_hi,
                Sbar=sbar,
                Om_kms_kpc=om, e_Om_lo=e_om_lo, e_Om_hi=e_om_hi,
                Rcr_kpc=rcr, e_Rcr_lo=e_rcr_lo, e_Rcr_hi=e_rcr_hi,
                R=R, e_R_lo=e_R_lo, e_R_hi=e_R_hi,
                in_cuomo_final=in_final,
                ref=ref,
            ))
    print(f"Cuomo+20 parsed {len(rows)} galaxies (final={sum(r['in_cuomo_final'] for r in rows)}, Lit={sum(r['subsample']=='Literature' for r in rows)}, CALIFA={sum(r['subsample']=='CALIFA' for r in rows)}, MaNGA={sum(r['subsample']=='MaNGA' for r in rows)})")
    return rows


def main():
    g23 = parse_geron23()
    gm22 = parse_garma22()
    guo19 = parse_guo19()
    gm20 = parse_garma20()
    c20 = parse_cuomo20()

    write_csv(DATA_OUT / "geron23.csv", g23)
    write_csv(DATA_OUT / "garma22.csv", gm22)
    write_csv(DATA_OUT / "guo19.csv", guo19)
    write_csv(DATA_OUT / "garma20.csv", gm20)
    write_csv(DATA_OUT / "cuomo20.csv", c20)

    # Report exact pairwise MaNGA overlaps!
    s23 = {r["manga_id"] for r in g23 if math.isfinite(r["R"]) and r["R"] > 0}
    s22 = {r["manga_id"] for r in gm22 if math.isfinite(r["R"]) and r["R"] > 0}
    s19 = {r["manga_id"] for r in guo19 if math.isfinite(r["R_ph_l"]) and r["R_ph_l"] > 0}
    s20 = {r["manga_id"] for r in gm20 if r["manga_id"] and math.isfinite(r["R"]) and r["R"] > 0}
    print("\n=== Exact Pairwise MaNGA Overlaps ===")
    print(f"  Geron+23 ({len(s23)}) n Garma+22 ({len(s22)}) = {len(s23 & s22)}")
    print(f"  Geron+23 ({len(s23)}) n Guo+19   ({len(s19)}) = {len(s23 & s19)}")
    print(f"  Geron+23 ({len(s23)}) n Garma+20 ({len(s20)}) = {len(s23 & s20)}")
    print(f"  Garma+22 ({len(s22)}) n Guo+19   ({len(s19)}) = {len(s22 & s19)}")
    print(f"  Garma+22 ({len(s22)}) n Garma+20 ({len(s20)}) = {len(s22 & s20)}")
    print(f"  Garma+20 ({len(s20)}) n Guo+19   ({len(s19)}) = {len(s20 & s19)}")
    print(f"  Triple overlap (Geron+23 n Garma+22 n Guo+19) = {len(s23 & s22 & s19)}")
    print(f"  Unique MaNGA galaxies across all 4 catalogs   = {len(s23 | s22 | s19 | s20)}")


if __name__ == "__main__":
    main()
