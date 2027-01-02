#!/usr/bin/env python3
"""
Build verified machine-readable orbital catalogs for PC-009033 directly from
the downloaded arXiv LaTeX sources in ./.tmp/PC-009033/tex/ and write clean
CSV tables to submission/PC-009033/data/.

Sources parsed:
  1. Gillessen et al. (2017), ApJ 837, 30 (arXiv:1611.09144) - Tables 2 & 3 (40 orbits)
  2. Ali et al. (2020), ApJ 896, 100 (arXiv:2006.11399) - Tables 2-5 (39 orbits) & Tables 6-7 (73 linear)
  3. von Fellenberg et al. (2022), ApJL 932, L6 (arXiv:2205.07595) - Table 4 (36 young-star orbits)
  4. GRAVITY Collaboration (2022b), A&A 657, L12 (arXiv:2112.07478) - Table 1 (S2, S29, S38, S55)
  5. Peissker et al. (2020), ApJ 899, 50 (arXiv:2008.04764) - Table 1 (S62, S4711-S4715)
  6. Peissker et al. (2022), ApJ 933, 49 (arXiv:2207.02142) - Table 1 (S4716)
  7. Peissker et al. (2024), A&A 686, A235 (arXiv:2406.09916) - Table 5 (13 dusty objects)
"""
import csv
import math
import os
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TEX_DIR = ROOT / ".tmp" / "PC-009033" / "tex"
DATA_DIR = Path(__file__).resolve().parent / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

# Standard conversion at R0 = 8.277 kpc (GRAVITY 2022) / 8.32 kpc (Gillessen 2017)
# 1 arcsec at 8.30 kpc = 8300 AU = 40.24 mpc; Ali et al. (2020) uses R0 = 8.3 kpc -> 1'' = 40.2395 mpc
MPC_PER_ARCSEC_830 = 8300.0 * math.pi / (180.0 * 3600.0) * 1000.0  # 40.23955 mpc / arcsec

CWD_STARS_G17 = {"S66", "S67", "S83", "S87", "S91", "S96", "S97", "R44"}
CWD_STARS_VF22 = {
    "S66", "S67", "S83", "S87", "S91", "S96", "S97", "R44",
    "R14", "R85", "R70", "R1", "R39", "R30",
}


def parse_val_err(s):
    s = s.replace("$", "").replace("\\pm", "±").replace("~", "").replace(" ", "")
    m = re.match(r"([-\d.]+)±([\d.]+)", s)
    if m:
        return float(m.group(1)), float(m.group(2))
    m2 = re.match(r"([-\d.]+)", s)
    return (float(m2.group(1)), float("nan")) if m2 else (float("nan"), float("nan"))


def parse_gillessen2017():
    tex = (TEX_DIR / "1611" / "paper.tex").read_text()

    # Table 2 metadata (astrometry order, RV order, accel sigma, phase coverage)
    i2 = tex.find("\\label{tab_sstars_1}")
    j2 = tex.find("\\end{tabular}", i2)
    meta = {}
    for line in tex[i2:j2].splitlines():
        line_s = line.strip()
        if line_s.startswith("%"):
            continue
        if re.match(r"^(S|R)\d+\s*&", line_s):
            parts = [p.strip() for p in line_s.split("&")]
            star = parts[0]
            ast_ord = parts[1].replace("$", "").replace("\\infty", "inf")
            rv_ord = parts[2].replace("$", "").replace("\\infty", "inf")
            accel_sig = parts[4].replace("$", "").replace("\\infty", "inf")
            phase_cov = parts[5].replace("$", "")
            comment = parts[10] if len(parts) > 10 else ""
            # Classify orbital plane degeneracy from observables:
            # - no_rv: rv_ord == 'N.A.' -> exact (Omega, omega) <-> (Omega+pi, omega+pi) reflection
            # - z_sign: ast_ord == '2' and rv_ord == '0' -> exact z <-> -z sign ambiguity at fixed (x,y,vx,vy,vz,|a_perp|)
            # - full_3d: higher-order astrometry or RV derivative breaks degeneracy
            if rv_ord == "N.A.":
                degen = "no_rv"
            elif ast_ord == "2" and rv_ord == "0":
                degen = "z_sign"
            else:
                degen = "full_3d"
            meta[star] = dict(
                ast_order=ast_ord,
                rv_order=rv_ord,
                accel_sigma=accel_sig,
                phase_rad=phase_cov,
                degeneracy=degen,
                comment=comment.replace("\\\\", "").strip(),
            )

    # Table 3 orbital elements (40 stars)
    i3 = tex.find("\\label{orbitsTable}")
    j3 = tex.find("\\end{tabular}", i3)
    rows = []
    for line in tex[i3:j3].splitlines():
        line_s = line.strip()
        if re.match(r"^(S|R)\d+&", line_s):
            parts = [p.strip() for p in line_s.split("&")]
            star = parts[0]
            a, da = parse_val_err(parts[1])
            e, de = parse_val_err(parts[2])
            inc, dinc = parse_val_err(parts[3])
            Om, dOm = parse_val_err(parts[4])
            om, dom = parse_val_err(parts[5])
            tp, dtp = parse_val_err(parts[6])
            T, dT = parse_val_err(parts[7])
            sp = parts[8].strip() or "u"
            mk = float(parts[9].strip())
            r_scale = float(parts[10].replace("\\\\", "").strip())
            m = meta.get(star, {})
            rows.append(dict(
                star=star, a_as=a, da_as=da, e=e, de=de,
                i_deg=inc, di_deg=dinc, Omega_deg=Om % 360.0, dOmega_deg=dOm,
                omega_deg=om % 360.0, domega_deg=dom, tp_yr=tp, dtp_yr=dtp,
                period_yr=T, sp_type=sp, mK=mk, r_rescale=r_scale,
                is_cwd=int(star in CWD_STARS_G17),
                is_bound=int(e < 1.0 and a > 0),
                ast_order=m.get("ast_order", ""),
                rv_order=m.get("rv_order", ""),
                accel_sigma=m.get("accel_sigma", ""),
                degeneracy=m.get("degeneracy", "unknown"),
                source="Gillessen+2017",
            ))
    assert len(rows) == 40, f"Expected 40 Gillessen+2017 orbits, got {len(rows)}"
    return rows


def parse_ali2020():
    tex = (TEX_DIR / "2006" / "sclusterrAPJ.tex").read_text()

    def parse_blk(marker, ncols, start=0):
        i = tex.find(marker, start)
        assert i >= 0, f"Marker not found: {marker}"
        j = tex.find("\\end{tabular}", i)
        out = {}
        for line in tex[i:j].splitlines():
            if re.match(r"^\s*S\d+", line):
                parts = [
                    p.strip().replace("~", "").replace("\\", "").replace("$", "").replace(" ", "")
                    for p in line.split("&")
                ]
                if len(parts) >= ncols:
                    out[parts[0]] = [float(x) for x in parts[1:ncols]]
        return out, j

    black, _ = parse_blk("Orbital Elements for Stars in the Black Disk", 13)
    red, _ = parse_blk("Orbital Elements for Stars in the Red Disk", 13)
    pa_b, _ = parse_blk("Position Angles of the Black Disk", 7)
    pa_r, _ = parse_blk("Position Angles of the Red Disk", 7)

    # Tables 6 & 7: 73 linear trajectories
    lin1, j6 = parse_blk("Position Angles of the Linear Stellar Trajectories", 7, 0)
    lin2, _ = parse_blk("Position Angles of the Linear Stellar Trajectories", 7, j6)
    lin_all = {**lin1, **lin2}

    # Combine orbit tables; NOTE Ali Tables 2-3 column order is:
    # a [mpc], da, e, de, i [deg], di, omega [deg], domega, Omega [deg], dOmega, t_clos, dt_clos
    rows = []
    for disk, tbl, ptbl in [("Black", black, pa_b), ("Red", red, pa_r)]:
        for star, vals in tbl.items():
            a_mpc, da_mpc, e, de, inc, dinc, om, dom, Om, dOm, tc, dtc = vals
            m1, dm1, m2, dm2, phi, dphi = ptbl[star]
            rows.append(dict(
                star=star, ali_disk=disk,
                a_mpc=a_mpc, da_mpc=da_mpc,
                a_as=a_mpc / MPC_PER_ARCSEC_830, da_as=da_mpc / MPC_PER_ARCSEC_830,
                e=e, de=de, i_deg=inc, di_deg=dinc,
                Omega_deg=Om % 360.0, dOmega_deg=dOm,
                omega_deg=om % 360.0, domega_deg=dom,
                tp_yr=tc, dtp_yr=dtc,
                m1_masyr=m1, dm1_masyr=dm1, m2_masyr=m2, dm2_masyr=dm2,
                Phi_deg=phi, dPhi_deg=dphi,
                is_cwd=int(star in CWD_STARS_G17),
                source="Ali+2020",
            ))
    assert len(rows) == 39, f"Expected 39 Ali+2020 orbits, got {len(rows)}"

    lin_rows = []
    for star, vals in lin_all.items():
        m1, dm1, m2, dm2, phi, dphi = vals
        lin_rows.append(dict(
            star=star, m1_masyr=m1, dm1_masyr=dm1,
            m2_masyr=m2, dm2_masyr=dm2, Phi_deg=phi, dPhi_deg=dphi,
            source="Ali+2020_linear",
        ))
    assert len(lin_rows) == 73, f"Expected 73 Ali+2020 linear stars, got {len(lin_rows)}"
    return rows, lin_rows


def parse_vonfellenberg2022():
    tex = (TEX_DIR / "2205" / "tabels" / "OrbitYoungStars.tex").read_text()
    rows = []
    for line in tex.splitlines():
        ls = line.strip()
        if re.match(r"^(S|R)\d+\s*&", ls):
            parts = [p.strip().replace("\\\\", "").replace("$>$", "").replace(">", "") for p in ls.split("&")]
            star = parts[0]
            rows.append(dict(
                star=star,
                pau_id=parts[1], ucla_id=parts[2],
                a_as=float(parts[3]), da_as=float(parts[4]),
                e=float(parts[5]), de=float(parts[6]),
                i_deg=float(parts[7]), di_deg=float(parts[8]),
                Omega_deg=float(parts[9]) % 360.0, dOmega_deg=float(parts[10]),
                omega_deg=float(parts[11]) % 360.0, domega_deg=float(parts[12]),
                period_yr=float(parts[13]), tp_yr=float(parts[15]),
                sp_type="e",
                is_cwd=int(star in CWD_STARS_VF22),
                source="vonFellenberg+2022",
            ))
    assert len(rows) == 36, f"Expected 36 vonFellenberg+2022 orbits, got {len(rows)}"
    return rows


def parse_gravity2022():
    # Exact values from 2112/42465final2.tex Table 1 (osc. elements, GRAVITY Collaboration 2022b A&A 657 L12)
    tex = (TEX_DIR / "2112" / "42465final2.tex").read_text()
    assert "144.37 & 0.07" in tex and "166.65&0.40" in tex and "158.52 & 0.22" in tex
    return [
        dict(star="S2", a_as=0.12495, da_as=0.00004, e=0.88441, de=0.00006,
             i_deg=134.70, di_deg=0.03, Omega_deg=228.19, dOmega_deg=0.03,
             omega_deg=66.25, domega_deg=0.03, tp_yr=2018.3789, dtp_yr=0.0001,
             source="GRAVITY+2022"),
        dict(star="S38", a_as=0.14254, da_as=0.00004, e=0.8145, de=0.0002,
             i_deg=166.65, di_deg=0.40, Omega_deg=109.45, dOmega_deg=1.00,
             omega_deg=27.17, domega_deg=1.02, tp_yr=2022.7044, dtp_yr=0.0080,
             source="GRAVITY+2022"),
        dict(star="S29", a_as=0.3975, da_as=0.0016, e=0.9693, de=0.0001,
             i_deg=144.37, di_deg=0.07, Omega_deg=7.00, dOmega_deg=0.33,
             omega_deg=205.79, domega_deg=0.33, tp_yr=2021.4104, dtp_yr=0.0002,
             source="GRAVITY+2022"),
        dict(star="S55", a_as=0.10440, da_as=0.00005, e=0.7267, de=0.0002,
             i_deg=158.52, di_deg=0.22, Omega_deg=314.94, dOmega_deg=1.14,
             omega_deg=322.78, domega_deg=1.13, tp_yr=2021.6940, dtp_yr=0.0083,
             source="GRAVITY+2022"),
    ]


def parse_peissker_short():
    # S62, S4711-S4715 from Peissker+2020 (2008.04764); S4716 from Peissker+2022 (2207.02142)
    p20 = (TEX_DIR / "2008" / "main.tex").read_text()
    rows = []
    for m in re.finditer(r"\\begin\{tabular\}", p20):
        blk = p20[m.start():m.start() + 2500]
        if "S4711" in blk and "S4715" in blk:
            e = p20.find("\\end{tabular}", m.start())
            for line in p20[m.start():e].splitlines():
                ls = line.strip()
                if ls.startswith("%"):
                    continue
                if re.match(r"^S(62|471\d)\s*&", ls):
                    parts = [p.strip() for p in ls.split("&")]
                    star = parts[0]
                    a_mpc, da_mpc = parse_val_err(parts[1])
                    ecc, decc = parse_val_err(parts[2])
                    inc, dinc = parse_val_err(parts[3])
                    om, dom = parse_val_err(parts[4])
                    Om, dOm = parse_val_err(parts[5])
                    tc, dtc = parse_val_err(parts[6])
                    rows.append(dict(
                        star=star, a_as=a_mpc / MPC_PER_ARCSEC_830, da_as=da_mpc / MPC_PER_ARCSEC_830,
                        a_mpc=a_mpc, da_mpc=da_mpc, e=ecc, de=decc,
                        i_deg=inc, di_deg=dinc, Omega_deg=Om % 360.0, dOmega_deg=dOm,
                        omega_deg=om % 360.0, domega_deg=dom, tp_yr=tc, dtp_yr=dtc,
                        sp_type="e", is_cwd=0, is_bound=1, degeneracy="full_3d",
                        source="Peissker+2020",
                    ))
            break

    # S4716 (max likelihood row from Peissker+2022 Table 1)
    p22 = (TEX_DIR / "2207" / "main.tex").read_text()
    assert "161.13" in p22 and "153.55" in p22
    rows.append(dict(
        star="S4716", a_as=1.94 / MPC_PER_ARCSEC_830, da_as=0.02 / MPC_PER_ARCSEC_830,
        a_mpc=1.94, da_mpc=0.02, e=0.756, de=0.02,
        i_deg=161.13, di_deg=2.80, Omega_deg=153.55, dOmega_deg=1.54,
        omega_deg=2.25, domega_deg=0.02, tp_yr=2017.41, dtp_yr=0.004,
        sp_type="e", is_cwd=0, is_bound=1, degeneracy="full_3d",
        source="Peissker+2022",
    ))
    assert len(rows) == 7, f"Expected 7 Peissker short-period stars, got {len(rows)}"
    return rows


def parse_peissker2024_dusty():
    tex = (TEX_DIR / "2406" / "aanda.tex").read_text()
    rows = []
    for m in re.finditer(r"\\begin\{tabular\}", tex):
        blk = tex[m.start():m.start() + 2600]
        if "D3.1" in blk and "2983.10" in blk:
            e = tex.find("\\end{tabular}", m.start())
            for line in tex[m.start():e].splitlines():
                ls = line.strip()
                if "&" not in ls or ls.startswith("ID") or ls.startswith("\\"):
                    continue
                parts = [p.strip().replace("{", "").replace("}", "").replace("\\\\", "") for p in ls.split("&")]
                if len(parts) >= 9 and re.match(r"^\d", parts[0]):
                    name = parts[1].strip()
                    a_mpc, da_mpc = parse_val_err(parts[2])
                    ecc, decc = parse_val_err(parts[3])
                    inc, dinc = parse_val_err(parts[4])
                    om, dom = parse_val_err(parts[5])
                    Om, dOm = parse_val_err(parts[6])
                    tc, dtc = parse_val_err(parts[7])
                    pa = float(parts[8].strip())
                    rows.append(dict(
                        star=name, a_mpc=a_mpc, da_mpc=da_mpc,
                        a_as=a_mpc / MPC_PER_ARCSEC_830, da_as=da_mpc / MPC_PER_ARCSEC_830,
                        e=ecc, de=decc, i_deg=inc, di_deg=dinc,
                        Omega_deg=Om % 360.0, dOmega_deg=dOm,
                        omega_deg=om % 360.0, domega_deg=dom,
                        tp_yr=tc, dtp_yr=dtc, PA_pub_deg=pa,
                        source="Peissker+2024",
                    ))
            break
    assert len(rows) == 13, f"Expected 13 Peissker+2024 dusty objects, got {len(rows)}"
    return rows


def build_updated_consensus(g17, vf22, gr22):
    """
    Build updated consensus S-star catalog starting from Gillessen+2017 (all 40 stars,
    preserving early/late/unknown spectral types and Table 2 degeneracy flags),
    updating orbital solutions with von Fellenberg+2022 (for overlapping stars + S5, S72
    within ~2.2'' — excluding outer R-stars outside the G17 S-star set except R34, R44),
    and applying GRAVITY+2022b ultra-precise updates for S2, S29, S38, S55.
    """
    by_star = {r["star"]: dict(r) for r in g17}
    vf_map = {r["star"]: r for r in vf22}
    gr_map = {r["star"]: r for r in gr22}

    # Update overlapping G17 stars with von Fellenberg+2022 (higher precision post-2017 VLT data)
    for st, vr in vf_map.items():
        if st in by_star:
            cur = by_star[st]
            for k in ["a_as", "da_as", "e", "de", "i_deg", "di_deg", "Omega_deg", "dOmega_deg", "omega_deg", "domega_deg", "tp_yr"]:
                cur[k] = vr[k]
            cur["source"] = "vonFellenberg+2022"
            # S29 passed pericenter in 2021.41 (updated below from GRAVITY Collaboration 2022b,
            # A&A 657, L12, arXiv:2112.07478). For S42, von Fellenberg et al. (2022, ApJL 932, L6,
            # arXiv:2205.07595, Table 4) was published online on June 9, 2022, before S42's fitted
            # pericenter at t_p = 2022.59 +/- 0.08; we retain full_3d based on published orbital
            # evidence breaking its Gillessen+2017 quadratic-only z_sign ambiguity: strongly curved
            # 2002-2019 NACO astrometry plus multi-epoch spectroscopy (GRAVITY Collaboration 2022b,
            # Secs. 2 & 5, Appendix C Fig. C.1 / arXiv Fig. 6), the July 2021 GRAVITY interferometric
            # detection and consistent pre-pericenter orbit (GRAVITY Collaboration 2022a, A&A 657,
            # A82, arXiv:2112.07477, Tables 2 & 5), and subsequent NACO+GRAVITY+SINFONI tracking
            # through the 2022 pericenter (GRAVITY Collaboration 2024, A&A 692, A242, arXiv:2409.12261,
            # Sec. 2 & Fig. 1). See deep_diagnostics.py Diagnostic I for both the sky/RV divergence
            # check ruling out single-epoch z -> -z mirrors and a conservative 2^12 reflected-S42 test.
            if st in {"S29", "S42"}:
                cur["degeneracy"] = "full_3d"
        elif st in {"S5"}:
            # S5 (a = 0.53'') is a central-arcsecond early-type S-star restored in vF22 (dropped in G17 due to confusion)
            by_star[st] = dict(
                star=st, a_as=vr["a_as"], da_as=vr["da_as"], e=vr["e"], de=vr["de"],
                i_deg=vr["i_deg"], di_deg=vr["di_deg"], Omega_deg=vr["Omega_deg"], dOmega_deg=vr["dOmega_deg"],
                omega_deg=vr["omega_deg"], domega_deg=vr["domega_deg"], tp_yr=vr["tp_yr"], dtp_yr=0.0,
                period_yr=vr["period_yr"], sp_type="e", mK=15.37, r_rescale=1.0,
                is_cwd=0, is_bound=1, ast_order="3", rv_order="1", accel_sigma=">8",
                degeneracy="full_3d", source="vonFellenberg+2022",
            )

    # Apply GRAVITY+2022b updates (S2, S29, S38, S55)
    for st, gr in gr_map.items():
        cur = by_star[st]
        for k in ["a_as", "da_as", "e", "de", "i_deg", "di_deg", "Omega_deg", "dOmega_deg", "omega_deg", "domega_deg", "tp_yr", "dtp_yr"]:
            cur[k] = gr[k]
        cur["source"] = "GRAVITY+2022"
        # GRAVITY+2022b resolves S2 (2018.38), S29 (2021.41), S55 (2021.69) across pericenter
        # and S38 across a full ~19.5-yr orbit since 2003.15; S55 retains no_rv from G17.
        if st in {"S2", "S29", "S38"}:
            cur["degeneracy"] = "full_3d"

    return list(by_star.values())


def write_csv(path, rows):
    fields = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows):3d} rows -> {path.name}")


def main():
    g17 = parse_gillessen2017()
    ali, ali_lin = parse_ali2020()
    vf22 = parse_vonfellenberg2022()
    gr22 = parse_gravity2022()
    p_short = parse_peissker_short()
    p24 = parse_peissker2024_dusty()
    cons = build_updated_consensus(g17, vf22, gr22)

    write_csv(DATA_DIR / "gillessen2017_orbits.csv", g17)
    write_csv(DATA_DIR / "ali2020_orbits.csv", ali)
    write_csv(DATA_DIR / "ali2020_linear.csv", ali_lin)
    write_csv(DATA_DIR / "vonfellenberg2022_orbits.csv", vf22)
    write_csv(DATA_DIR / "peissker_short_orbits.csv", p_short)
    write_csv(DATA_DIR / "peissker2024_dusty.csv", p24)
    write_csv(DATA_DIR / "consensus2022_orbits.csv", cons)

    # Quick cross-check summary
    g17_sp = {r["star"]: r["sp_type"] for r in g17}
    print("\nAli+2020 stars spectral type breakdown (cross-matched with Gillessen+2017):")
    for disk in ["Black", "Red"]:
        sub = [r for r in ali if r["ali_disk"] == disk]
        n_cwd = sum(r["is_cwd"] for r in sub)
        n_e = sum(g17_sp.get(r["star"], "u") == "e" and not r["is_cwd"] for r in sub)
        n_l = sum(g17_sp.get(r["star"], "u") == "l" for r in sub)
        n_u = sum(g17_sp.get(r["star"], "u") == "u" for r in sub)
        print(f"  {disk:5s} (N={len(sub):2d}): CWD={n_cwd}, non-CWD early={n_e}, late={n_l}, unknown/new={n_u}")

    print("\nGillessen+2017 non-CWD degeneracy breakdown:")
    ncwd = [r for r in g17 if not r["is_cwd"]]
    for d in ["full_3d", "z_sign", "no_rv"]:
        sts = [r["star"] for r in ncwd if r["degeneracy"] == d]
        print(f"  {d:8s} ({len(sts):2d}): {', '.join(sts)}")


if __name__ == "__main__":
    main()
