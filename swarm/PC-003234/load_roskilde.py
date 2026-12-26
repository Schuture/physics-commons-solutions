#!/usr/bin/env python3
"""
Unified loader for all Roskilde Glass and Time Data Repository spectra used in PC-003234.
Returns a list of SpectrumRecord objects with positive loss y(freq) and optional real part x(freq).
All frequencies are in Hz; temperatures in K; pressures in MPa (0.1 for ambient).
"""
from dataclasses import dataclass
from pathlib import Path
import re
import numpy as np


@dataclass
class SpectrumRecord:
    dataset: str
    liquid: str
    chem_class: str
    modality: str          # 'diel', 'shear_G', 'shear_Jret', 'bulk_K', 'diel_highP'
    temp_K: float
    pres_MPa: float
    freq_Hz: np.ndarray
    loss: np.ndarray       # positive loss (eps'', G'', J''_ret, or K'')
    real: np.ndarray | None
    source_file: str


def _load_matrix(path: Path, delim=None) -> np.ndarray:
    rows = []
    with open(path, "r", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#") or s.startswith("%"):
                continue
            parts = s.split(delim) if delim else s.split()
            try:
                vals = [float(x) for x in parts if x != ""]
            except ValueError:
                continue
            if vals:
                rows.append(vals)
    if not rows:
        return np.empty((0, 0))
    ncol = max(len(r) for r in rows)
    arr = np.full((len(rows), ncol), np.nan)
    for i, r in enumerate(rows):
        arr[i, :len(r)] = r
    return arr


def _clean_pair(f, loss, real=None):
    f = np.asarray(f, dtype=float)
    loss = np.asarray(loss, dtype=float)
    if real is not None:
        real = np.asarray(real, dtype=float)
    # Orient sign if majority of nonzero finite entries are negative
    nz = np.isfinite(loss) & (loss != 0.0) & np.isfinite(f) & (f > 0)
    if np.sum(nz) < 5:
        return None
    if np.median(loss[nz]) < 0:
        loss = -loss
    ok = nz & (loss > 0)
    if np.sum(ok) < 8:
        return None
    order = np.argsort(f[ok])
    f_c = f[ok][order]
    l_c = loss[ok][order]
    r_c = real[ok][order] if real is not None else None
    # Remove duplicate frequencies (keep mean)
    uf, inv = np.unique(f_c, return_inverse=True)
    if len(uf) != len(f_c):
        l_u = np.zeros_like(uf)
        r_u = np.zeros_like(uf) if r_c is not None else None
        cnt = np.zeros_like(uf)
        np.add.at(l_u, inv, l_c)
        if r_c is not None:
            np.add.at(r_u, inv, r_c)
        np.add.at(cnt, inv, 1.0)
        f_c = uf
        l_c = l_u / cnt
        r_c = (r_u / cnt) if r_c is not None else None
    return f_c, l_c, r_c


# Chemical-class taxonomy (broad, conservative molecular classes)
CLASS_MAP = {
    "DC704": "apolar_vdW_siloxane",
    "DC705": "apolar_vdW_siloxane",
    "5PPE": "apolar_vdW",
    "Squalane": "apolar_vdW",
    "TPE": "apolar_vdW",
    "DHIQ": "weakly_polar_vdW",
    "PB20": "oligomer_polybutadiene",
    "PIB680": "oligomer_polyisobutylene",
    "nPB": "apolar_vdW",
    "MMT": "polar_vdW",
    "BP2IB": "polar_vdW",
    "DCHMS": "polar_vdW",
    "APAED": "polar_vdW",
    "23EPPE": "polar_vdW",
    "MTHF": "polar_vdW",
    "TPP": "polar_vdW_phosphate",
    "TCP": "polar_vdW_phosphate",
    "DEP": "polar_vdW_phthalate",
    "DBP": "polar_vdW_phthalate",
    "DiIsoBP": "polar_vdW_phthalate",
    "DOP": "polar_vdW_phthalate",
    "TolPyr": "polar_vdW_mixture",
    "SSA": "H_bonded_acid_ester",
    "PoC": "H_bonded_phenol",
    "Isoeugenol": "H_bonded_phenol",
    "mTol": "H_bonded_amine",
    "nMC": "polar_vdW_amide",
    "DPGDME": "polar_vdW_ether",
    "PPG400": "oligomer_glycol",
    "TODDA": "H_bonded_diamine",
    "Glycerol": "H_bonded_polyol",
    "PG": "H_bonded_polyol",
    "126HT": "H_bonded_polyol",
    "TPG": "H_bonded_polyol",
    "Sorbitol": "H_bonded_polyol",
    "Xylitol": "H_bonded_polyol",
    "2MP24D": "H_bonded_polyol",
    "2-butanol": "monoalcohol",
    "2E1H": "monoalcohol",
    "2M3H": "monoalcohol_ring",
    "3M3H": "monoalcohol_ring",
    "4M3H": "monoalcohol_ring",
    "5M3H": "monoalcohol_chain",
    "6M3H": "monoalcohol_chain",
}

JCP130_NAME = {
    "2Methylpentane2_4diol": ("2MP24D", ["2MP24D_2"]),
    "2_3Epoxypropyl_Phenylether": ("23EPPE", ["23EPPE"]),
    "2phenyl5acetomethyl5ethyl1_3dioxocyclohexane": ("APAED", ["APAED"]),
    "Biphenyl2yl_isobutylate": ("BP2IB", ["BP2IB"]),
    "Di_iso_butyl_Phthalate": ("DiIsoBP", ["DisoBP"]),
    "Dicyclohexyl2methyl_succinate": ("DCHMS", ["DCHMS"]),
    "Diethyl_Phthalate": ("DEP", ["DEP2"]),
    "Dipropyleneglycol_Dimethyleter": ("DPGDME", ["DPGDME"]),
    "Glycerol": ("Glycerol", ["Glycerol"]),
    "Isoeugenol": ("Isoeugenol", ["Isoeugenol"]),
    "Methyl_m_toluate": ("MMT", ["MMT"]),
    "Methyltetrahydrofuran": ("MTHF", ["MTHF"]),
    "PPG_400": ("PPG400", ["PPG"]),
    "PropyleneGlycol": ("PG", ["PG"]),
    "SalicylsalicylicAcid": ("SSA", ["SSA"]),
    "Sorbitol": ("Sorbitol", ["Sorbitol"]),
    "Tetraphenyltetramethyltrisiloxane": ("DC704", ["DC704"]),
    "Tricresyl_Phosphate": ("TCP", ["TCP_2"]),
    "TrimethylpentaphenylTrisiloxane": ("DC705", ["DC705_2"]),
    "Trioxatridecane_diamine": ("TODDA", ["TODDA1", "TODDA2"]),
    "Triphenyl_phosphite": ("TPP", ["TPP1", "TPP2"]),
    "Xylitol": ("Xylitol", ["Xylitol"]),
    "alpha_phenyl_o_cresol": ("PoC", ["PoC_2"]),
    "nMethylcaprolactam": ("nMC", ["nMC"]),
    "nPropyl_Benzene": ("nPB", ["nPB"]),
}


def _load_comma_T_table(path_im: Path, path_re: Path | None):
    """Parse DOPimag.txt / Tol_pyr_*imag.txt header 'freq , T= 219.97 , ...' tables."""
    lines = path_im.read_text(errors="ignore").splitlines()
    hdr_idx = None
    for i, ln in enumerate(lines[:10]):
        if "T=" in ln or "T =" in ln:
            hdr_idx = i
            break
    if hdr_idx is None:
        return []
    temps = [float(m) for m in re.findall(r"T\s*=\s*([0-9.eE+\-]+)", lines[hdr_idx])]
    rows = []
    for ln in lines[hdr_idx + 1:]:
        parts = [p.strip() for p in ln.split(",") if p.strip()]
        if len(parts) < 2:
            continue
        try:
            rows.append([float(x) for x in parts])
        except ValueError:
            continue
    if not rows:
        return []
    ncol = len(rows[0])
    M = np.array([r for r in rows if len(r) == ncol], dtype=float)
    Mr = None
    if path_re is not None and path_re.exists():
        rlines = path_re.read_text(errors="ignore").splitlines()
        rrows = []
        for ln in rlines[hdr_idx + 1:]:
            parts = [p.strip() for p in ln.split(",") if p.strip()]
            if len(parts) == ncol:
                try:
                    rrows.append([float(x) for x in parts])
                except ValueError:
                    continue
        if len(rrows) == len(M):
            Mr = np.array(rrows, dtype=float)
    out = []
    nT = min(len(temps), M.shape[1] - 1)
    for j in range(nT):
        rc = Mr[:, j + 1] if Mr is not None else None
        out.append((temps[j], M[:, 0], M[:, j + 1], rc))
    return out


def load_all(extracted_dir: Path, duplicate_log=None) -> list[SpectrumRecord]:
    """Read the survey records and optionally document exact numerical overlaps."""
    records: list[SpectrumRecord] = []

    # 1. JCP 130, 154508 (2009) - Nielsen et al., selected raw dielectric series
    b130 = extracted_dir / "J_Chem_Phys_130_154508_data"
    if b130.exists():
        for folder, (liq, prefs) in JCP130_NAME.items():
            for pref in prefs:
                fp = b130 / folder / f"{pref}_Freq.dat"
                ip = b130 / folder / f"{pref}_Imag.dat"
                rp = b130 / folder / f"{pref}_Real.dat"
                tp = b130 / folder / f"{pref}_Temp.dat"
                if not (fp.exists() and ip.exists() and tp.exists()):
                    continue
                F = _load_matrix(fp)
                imag = _load_matrix(ip)
                R = _load_matrix(rp) if rp.exists() else None
                Tmat = _load_matrix(tp)
                if F.size == 0 or imag.size == 0 or Tmat.size == 0:
                    continue
                if imag.ndim == 2 and imag.shape[0] != F.shape[0]:
                    continue
                # Average two-row Temp files (start/end temperature of each sweep)
                T = np.nanmean(Tmat, axis=0) if Tmat.shape[0] == 2 else Tmat.ravel()
                # If column count mismatches T length (e.g., extra empty/unlabeled columns), skip unlabeled series conservatively
                if imag.shape[1] != len(T):
                    continue
                for j in range(len(T)):
                    fcol = F[:, j] if F.ndim == 2 and F.shape[1] > j else F[:, 0]
                    rcol = R[:, j] if (R is not None and R.shape == imag.shape) else None
                    cl = _clean_pair(fcol, imag[:, j], rcol)
                    if cl is None:
                        continue
                    records.append(SpectrumRecord(
                        dataset="JCP130_2009",
                        liquid=liq,
                        chem_class=CLASS_MAP[liq],
                        modality="diel",
                        temp_K=float(T[j]),
                        pres_MPa=0.1,
                        freq_Hz=cl[0], loss=cl[1], real=cl[2],
                        source_file=f"{folder}/{pref}",
                    ))
        # Extra .txt dielectric tables: DOP and Toluene-pyridine 17%
        for folder, liq, imn, ren in [
            ("Dioctyl_Phthalate", "DOP", "DOPimag.txt", "DOPreal.txt"),
            ("Toluene_pyridine_mixture", "TolPyr", "Tol_pyr_1imag.txt", "Tol_pyr_1real.txt"),
            ("Toluene_pyridine_mixture", "TolPyr", "Tol_pyr_2imag.txt", "Tol_pyr_2real.txt"),
        ]:
            imp = b130 / folder / imn
            rep = b130 / folder / ren
            if imp.exists():
                for tval, fv, lv, rv in _load_comma_T_table(imp, rep):
                    cl = _clean_pair(fv, lv, rv)
                    if cl is None:
                        continue
                    records.append(SpectrumRecord(
                        dataset="JCP130_2009",
                        liquid=liq,
                        chem_class=CLASS_MAP[liq],
                        modality="diel",
                        temp_K=float(tval),
                        pres_MPa=0.1,
                        freq_Hz=cl[0], loss=cl[1], real=cl[2],
                        source_file=f"{folder}/{imn}",
                    ))

    # 2. JCP 123, 234511 (2005) - Jakobsen, Niss, Olsen (7 paired diel + shear)
    b123 = extracted_dir / "J_Chem_Phys_123_234511_data"
    map123 = {"DC704": "DC704", "DHIQ": "DHIQ", "PB20": "PB20", "PPE": "5PPE",
              "Squalane": "Squalane", "TPE": "TPE", "TPG": "TPG"}
    if b123.exists():
        for folder, liq in map123.items():
            for kind, mod in [("diel", "diel"), ("shear", "shear_G")]:
                fp = b123 / folder / f"{kind}Fr.dat"
                ip = b123 / folder / f"{kind}Im.dat"
                rp = b123 / folder / f"{kind}Re.dat"
                tp = b123 / folder / f"{kind}Temp.dat"
                if not fp.exists():
                    continue
                F = _load_matrix(fp).ravel()
                imag = _load_matrix(ip)
                R = _load_matrix(rp) if rp.exists() else None
                T = _load_matrix(tp).ravel()
                for j in range(min(imag.shape[1], len(T))):
                    rcol = R[:, j] if (R is not None and R.shape == imag.shape) else None
                    cl = _clean_pair(F, imag[:, j], rcol)
                    if cl is None:
                        continue
                    records.append(SpectrumRecord(
                        dataset="JCP123_2005",
                        liquid=liq,
                        chem_class=CLASS_MAP[liq],
                        modality=mod,
                        temp_K=float(T[j]),
                        pres_MPa=0.1,
                        freq_Hz=cl[0], loss=cl[1], real=cl[2],
                        source_file=f"{folder}/{kind}",
                    ))

    # 3. JCP 129, 184502 (2008) - Jakobsen et al. (2 monoalcohols, diel + shear)
    b129 = extracted_dir / "J_Chem_Phys_129_184502_data"
    if b129.exists():
        for sub, liq, mod in [
            ("Dielectric-2-butanol", "2-butanol", "diel"),
            ("Shear-2-butanol", "2-butanol", "shear_G"),
            ("Dielectric-2-ethyl-1-hexanol", "2E1H", "diel"),
            ("Shear-2-ethyl-1-hexanol", "2E1H", "shear_G"),
        ]:
            p = b129 / sub
            if not p.exists():
                continue
            F = _load_matrix(p / "Fr.dat").ravel()
            imag = _load_matrix(p / "Im.dat")
            R = _load_matrix(p / "Re.dat") if (p / "Re.dat").exists() else None
            T = _load_matrix(p / "Temp.dat").ravel()
            for j in range(min(imag.shape[1], len(T))):
                rcol = R[:, j] if (R is not None and R.shape == imag.shape) else None
                cl = _clean_pair(F, imag[:, j], rcol)
                if cl is None:
                    continue
                records.append(SpectrumRecord(
                    dataset="JCP129_2008",
                    liquid=liq,
                    chem_class=CLASS_MAP[liq],
                    modality=mod,
                    temp_K=float(T[j]),
                    pres_MPa=0.1,
                    freq_Hz=cl[0], loss=cl[1], real=cl[2],
                    source_file=sub,
                ))

    # 4. JCP 154, 184508 (2021) - Roed et al. (126HT & Squalane: diel, shear, bulk)
    b154 = extracted_dir / "J_Chem_Phys_154_184508_2021_data"
    if b154.exists():
        for folder, liq, pref in [("Hexanetriol", "126HT", "hexanetriol"), ("Squalane", "Squalane", "squalane")]:
            for suffix, mod in [("epsilon", "diel"), ("G", "shear_G"), ("K", "bulk_K")]:
                p = b154 / folder / "spectra" / f"{pref}_sp_{suffix}"
                if not p.exists():
                    continue
                M = _load_matrix(p)
                if M.shape[1] < 4:
                    continue
                # Cols: freq, real, imag, temp
                for tval in np.unique(M[np.isfinite(M[:, 3]), 3]):
                    mk = np.isclose(M[:, 3], tval, atol=1e-4)
                    cl = _clean_pair(M[mk, 0], M[mk, 2], M[mk, 1])
                    if cl is None:
                        continue
                    records.append(SpectrumRecord(
                        dataset="JCP154_2021",
                        liquid=liq,
                        chem_class=CLASS_MAP[liq],
                        modality=mod,
                        temp_K=float(tval),
                        pres_MPa=0.1,
                        freq_Hz=cl[0], loss=cl[1], real=cl[2],
                        source_file=f"{folder}/{pref}_sp_{suffix}",
                    ))

    # 5. JPCB 112, 16320 (2008) - Maggi et al. (5 shear liquids)
    b112 = extracted_dir / "J_Phys_Chem_B_112_16320_data"
    map112 = {"1_2_propanediol": "PG", "DBP": "DBP", "DC705": "DC705", "DEP": "DEP", "m-touluidine": "mTol"}
    if b112.exists():
        for folder, liq in map112.items():
            p = b112 / folder
            if not p.exists():
                continue
            for imf in sorted(p.glob("ImG*.dat")):
                m = re.search(r"ImG(\d+)", imf.name)
                if not m:
                    continue
                tstr = m.group(1)
                frf = p / f"fr{tstr}.dat"
                ref = p / f"ReG{tstr}.dat"
                if not frf.exists():
                    continue
                F = _load_matrix(frf).ravel()
                imag = _load_matrix(imf).ravel()
                R = _load_matrix(ref).ravel() if ref.exists() else None
                cl = _clean_pair(F, imag, R)
                if cl is None:
                    continue
                records.append(SpectrumRecord(
                    dataset="JPCB112_2008",
                    liquid=liq,
                    chem_class=CLASS_MAP[liq],
                    modality="shear_G",
                    temp_K=float(tstr),
                    pres_MPa=0.1,
                    freq_Hz=cl[0], loss=cl[1], real=cl[2],
                    source_file=f"{folder}/{imf.name}",
                ))

    # 6. PCCP 20, 1716 (2018) - Jensen et al. (Neat glycerol + glycerol-water shear)
    #    Seven GlyNeat files have the same numerical bodies as GlyWat files.
    #    Retain the original survey convention of keeping the GlyWat copy.
    bpccp = extracted_dir / "PCCP_20_1716_2018_data"
    if bpccp.exists():
        pccp_entries = []
        mixture_files = {}
        for tf in sorted(bpccp.glob("*.txt")):
            if "readme" in tf.name.lower():
                continue
            m = re.match(r"([A-Za-z0-9]+)_(\d+)K\.txt", tf.name)
            if not m:
                continue
            pref, tstr = m.group(1), m.group(2)
            body = "\n".join(
                ln.strip() for ln in tf.read_text(errors="ignore").splitlines()
                if ln.strip() and not ln.strip().startswith("#")
            )
            if pref != "GlyNeat":
                mixture_files[body] = tf.name
            pccp_entries.append((tf, pref, tstr, body))
        for tf, pref, tstr, body in pccp_entries:
            if pref == "GlyNeat" and body in mixture_files:
                if duplicate_log is not None:
                    duplicate_log.append({"group": "PCCP20_2018", "omitted": tf.name,
                                          "retained": mixture_files[body]})
                continue
            liq = "Glycerol" if pref == "GlyNeat" else pref
            cclass = "H_bonded_polyol" if pref == "GlyNeat" else "H_bonded_mixture"
            M = _load_matrix(tf)
            if M.shape[1] < 3:
                continue
            cl = _clean_pair(M[:, 0], M[:, 2], M[:, 1])
            if cl is None:
                continue
            records.append(SpectrumRecord(
                dataset="PCCP20_2018",
                liquid=liq,
                chem_class=cclass,
                modality="shear_G",
                temp_K=float(tstr),
                pres_MPa=0.1,
                freq_Hz=cl[0], loss=cl[1], real=cl[2],
                source_file=tf.name,
            ))

    # 7. JCP 138, 12A543 (2013) - Hecksher et al. (DC704 & 5PPE shear + bulk)
    b138 = extracted_dir / "J_Chem_Phys_138_12A543_data"
    if b138.exists():
        for folder, liq in [("DC704", "DC704"), ("PPE", "5PPE")]:
            for kind, mod in [("shear", "shear_G"), ("bulk", "bulk_K")]:
                p = b138 / folder
                fp = p / f"{kind}Fr.dat"
                if not fp.exists():
                    continue
                F = _load_matrix(fp).ravel()
                imag = _load_matrix(p / f"{kind}Im.dat")
                R = _load_matrix(p / f"{kind}Re.dat") if (p / f"{kind}Re.dat").exists() else None
                T = _load_matrix(p / f"{kind}Temp.dat").ravel()
                for j in range(min(imag.shape[1], len(T))):
                    rcol = R[:, j] if (R is not None and R.shape == imag.shape) else None
                    cl = _clean_pair(F, imag[:, j], rcol)
                    if cl is None:
                        continue
                    records.append(SpectrumRecord(
                        dataset="JCP138_2013",
                        liquid=liq,
                        chem_class=CLASS_MAP[liq],
                        modality=mod,
                        temp_K=float(T[j]),
                        pres_MPa=0.1,
                        freq_Hz=cl[0], loss=cl[1], real=cl[2],
                        source_file=f"{folder}/{kind}",
                    ))

    # 8. JCP 141, 101104 (2014) - Hecksher & Jakobsen (5 octanol isomers at 182.5 K + 2M3H T-series)
    b141 = extracted_dir / "J_Chem_Phys_141_101104_data"
    if b141.exists():
        p182 = b141 / "at_182_5K"
        for k in [2, 3, 4, 5, 6]:
            liq = f"{k}M3H"
            for pref, mod in [("epsilon_imag", "diel"), ("G_imag", "shear_G")]:
                fp = p182 / f"{pref}_{k}-methyl-3-heptanol.dat"
                if not fp.exists():
                    continue
                M = _load_matrix(fp)
                if M.shape[1] < 2:
                    continue
                cl = _clean_pair(M[:, 0], M[:, 1])
                if cl is None:
                    continue
                records.append(SpectrumRecord(
                    dataset="JCP141_2014",
                    liquid=liq,
                    chem_class=CLASS_MAP[liq],
                    modality=mod,
                    temp_K=182.5,
                    pres_MPa=0.1,
                    freq_Hz=cl[0], loss=cl[1], real=None,
                    source_file=f"at_182_5K/{fp.name}",
                ))
        p2m = b141 / "2M3H"
        for df in sorted(p2m.glob("2M3H_imag_*.dat")):
            m = re.match(r"2M3H_imag_(\d+)(?:_(\d+))?\.dat", df.name)
            if not m:
                continue
            tval = float(m.group(1) + ("." + m.group(2) if m.group(2) else ""))
            M = _load_matrix(df)
            if M.shape[1] < 2:
                continue
            cl = _clean_pair(M[:, 0], M[:, 1])
            if cl is None:
                continue
            records.append(SpectrumRecord(
                dataset="JCP141_2014_2M3H_T",
                liquid="2M3H",
                chem_class=CLASS_MAP["2M3H"],
                modality="shear_G",
                temp_K=tval,
                pres_MPa=0.1,
                freq_Hz=cl[0], loss=cl[1], real=None,
                source_file=f"2M3H/{df.name}",
            ))

    # 9. JCP 146, 154504 (2017) - Hecksher et al. (Squalane shear + bulk)
    #    Compare all frequency, storage and loss values for squalane bulk
    #    spectra. Temperature labels in the 2021 archive differ by -0.35 K.
    existing_sq_bulk = {}
    for r0 in records:
        if r0.dataset == "JCP154_2021" and r0.liquid == "Squalane" and r0.modality == "bulk_K":
            sig = np.column_stack((r0.freq_Hz, r0.real, r0.loss)).tobytes()
            existing_sq_bulk[sig] = r0
    b146 = extracted_dir / "J_Chem_Phys_146_154504_2017_data"
    if b146.exists():
        for tf in sorted(b146.glob("squalane_*.txt")):
            m = re.match(r"squalane_(shear|bulk)_(\d+(?:\.\d+)?)K\.txt", tf.name)
            if not m:
                continue
            mod = "shear_G" if m.group(1) == "shear" else "bulk_K"
            tval = float(m.group(2))
            M = _load_matrix(tf)
            if M.shape[1] < 3:
                continue
            cl = _clean_pair(M[:, 0], M[:, 2], M[:, 1])
            if cl is None:
                continue
            if mod == "bulk_K":
                sig = np.column_stack((cl[0], cl[2], cl[1])).tobytes()
                if sig in existing_sq_bulk:
                    if duplicate_log is not None:
                        retained = existing_sq_bulk[sig]
                        duplicate_log.append({"group": "Squalane_bulk", "omitted": tf.name,
                                              "retained": retained.dataset + "/" + retained.source_file,
                                              "retained_temp_K": retained.temp_K})
                    continue
            records.append(SpectrumRecord(
                dataset="JCP146_2017",
                liquid="Squalane",
                chem_class=CLASS_MAP["Squalane"],
                modality=mod,
                temp_K=tval,
                pres_MPa=0.1,
                freq_Hz=cl[0], loss=cl[1], real=cl[2],
                source_file=tf.name,
            ))

    # 10. JCP 139, 101101 (2013) - Roed et al. (high-pressure dielectric isochronal superposition)
    b139 = extracted_dir / "J_Chem_Phys_139_101101_data"
    if b139.exists():
        for liq in ["126HT", "5PPE", "Glycerol", "DEP"]:
            p = b139 / liq
            if not (p / "dielIm.dat").exists():
                continue
            lfr = _load_matrix(p / "logfr.dat", delim=",").ravel()
            F = 10.0 ** lfr
            imag = _load_matrix(p / "dielIm.dat", delim=",")
            R = _load_matrix(p / "dielRe.dat", delim=",") if (p / "dielRe.dat").exists() else None
            T = _load_matrix(p / "temp.dat", delim=",").ravel()
            P = _load_matrix(p / "pres.dat", delim=",").ravel()
            for j in range(min(imag.shape[1], len(T), len(P))):
                rcol = R[:, j] if (R is not None and R.shape == imag.shape) else None
                cl = _clean_pair(F, imag[:, j], rcol)
                if cl is None:
                    continue
                records.append(SpectrumRecord(
                    dataset="JCP139_2013_HP",
                    liquid=liq,
                    chem_class=CLASS_MAP[liq],
                    modality="diel_highP",
                    temp_K=float(T[j]),
                    pres_MPa=float(P[j]),
                    freq_Hz=cl[0], loss=cl[1], real=cl[2],
                    source_file=f"{liq}_P{P[j]:.1f}",
                ))

    # 11. JNCS 357, 267 (2011) - Jakobsen et al. (PIB680 shear)
    bjncs = extracted_dir / "J_non_Cryst_Solids_357_267_data" / "Polyisobutylene_PIB680_shear"
    if bjncs.exists():
        F = _load_matrix(bjncs / "Fr.dat").ravel()
        imag = _load_matrix(bjncs / "Im.dat")
        R = _load_matrix(bjncs / "Re.dat") if (bjncs / "Re.dat").exists() else None
        T = _load_matrix(bjncs / "Temp.dat").ravel()
        for j in range(min(imag.shape[1], len(T))):
            rcol = R[:, j] if (R is not None and R.shape == imag.shape) else None
            cl = _clean_pair(F, imag[:, j], rcol)
            if cl is None:
                continue
            records.append(SpectrumRecord(
                dataset="JNCS357_2011",
                liquid="PIB680",
                chem_class=CLASS_MAP["PIB680"],
                modality="shear_G",
                temp_K=float(T[j]),
                pres_MPa=0.1,
                freq_Hz=cl[0], loss=cl[1], real=cl[2],
                source_file="PIB680",
            ))

    return records


def load_nielsen_minslope_table(extracted_dir: Path) -> list[dict]:
    """Load the 53-liquid published summary table in JCP130_2009/1MinimumSlope for cross-check."""
    ms_dir = extracted_dir / "J_Chem_Phys_130_154508_data" / "1MinimumSlope"
    out = []
    if not ms_dir.exists():
        return out
    for df in sorted(ms_dir.glob("*.dat")):
        lines = df.read_text(errors="ignore").splitlines()
        if not lines:
            continue
        header = lines[0].strip()
        # DCMMS.dat has one header line. Most other files have two.
        if header.startswith("Temperature"):
            header = df.stem
        for line in lines:
            parts = line.split()
            if len(parts) < 5:
                continue
            try:
                T, lfm, lem, slope, whalf = [float(x) for x in parts[:5]]
            except ValueError:
                continue
            if not (np.isfinite(T) and np.isfinite(lfm) and np.isfinite(slope) and np.isfinite(whalf)):
                continue
            out.append({
                "abbrev": df.stem,
                "name": header,
                "temp_K": T,
                "log10_fmax": lfm,
                "log10_emax": lem,
                "alpha_min": slope,
                "beta_min": abs(slope),
                # Eq. (2) in Nielsen et al. This column is dimensionless.
                "right_half_width_in_Debye_units": whalf,
            })
    return out


if __name__ == "__main__":
    base = Path(".tmp/PC-003234/extracted")
    recs = load_all(base)
    from collections import Counter
    print(f"Total spectrum records loaded: {len(recs)}")
    by_mod = Counter(r.modality for r in recs)
    print("By modality:", dict(by_mod))
    by_ds = Counter(r.dataset for r in recs)
    print("By dataset:", dict(by_ds))
    liqs_by_mod = {}
    for r in recs:
        liqs_by_mod.setdefault(r.modality, set()).add(r.liquid)
    for m, s in sorted(liqs_by_mod.items()):
        print(f"  {m} ({len(s)} liquids): {sorted(s)}")
    paired = sorted(liqs_by_mod.get("diel", set()) & liqs_by_mod.get("shear_G", set()))
    print(f"Paired diel & shear_G ({len(paired)} liquids): {paired}")
    ms = load_nielsen_minslope_table(base)
    print(f"Nielsen 1MinimumSlope table: {len(ms)} rows, {len(set(x['abbrev'] for x in ms))} liquids")
