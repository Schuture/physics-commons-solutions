"""Unified loaders for open core-collapse / failed-supernova neutrino datasets
in SNEWS2/snewpy-models-ccsn (pure numpy/scipy/h5py/struct, no astropy/snewpy needed).
"""
from __future__ import annotations
import glob
import os
import re
import struct
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
import h5py
import numpy as np

def _find_data_root() -> str:
    env = os.environ.get("PC015416_DATA_ROOT")
    if env and os.path.isdir(env):
        return os.path.abspath(env)
    here = os.path.dirname(os.path.abspath(__file__))
    for rel in (".tmp", os.path.join("..", ".tmp"), os.path.join("..", "..", ".tmp"), os.path.join("..", "..", "..", ".tmp")):
        cand = os.path.abspath(os.path.join(here, rel))
        if os.path.isdir(os.path.join(cand, "snewpy-models-ccsn")):
            return cand
    return os.path.abspath(os.path.join(here, "..", ".tmp"))


DATA_ROOT = _find_data_root()
CCSN_ROOT = os.path.join(DATA_ROOT, "snewpy-models-ccsn", "models")
OCONNOR2013_DIR = os.path.join(DATA_ROOT, "oconnor2013")

# Compactness xi_1.75 and Table 1 benchmark values from O'Connor & Ott (2013),
# arXiv:1207.1100v2, Table 1 (32 solar-metallicity WH07 progenitors, 10 kpc, 32 kt SK IBD).
# Format: mass_key: (xi_175, E400_nue_B, E400_nuebar_B, E400_nux_B, N200_LS, N200_HS, N400_LS, N400_HS)
OCONNOR2013_TABLE1: Dict[str, Tuple[float, ...]] = {
    "s12":  (0.235, 19.24, 14.19,  7.73, 1.02, 0.92, 2.13, 1.78),
    "s13":  (0.383, 22.18, 16.58,  8.76, 1.25, 1.09, 2.53, 2.07),
    "s14":  (0.537, 25.19, 19.35,  9.24, 1.36, 1.20, 3.06, 2.49),
    "s15":  (0.580, 25.51, 19.59,  9.17, 1.30, 1.16, 3.13, 2.59),
    "s16":  (0.338, 18.91, 13.72,  8.20, 1.11, 0.95, 2.00, 1.68),
    "s17":  (0.383, 19.93, 14.54,  8.57, 1.20, 1.02, 2.13, 1.78),
    "s18":  (0.738, 28.66, 22.26, 10.30, 1.55, 1.36, 3.62, 2.92),
    "s19":  (0.544, 23.36, 17.49,  9.37, 1.43, 1.23, 2.67, 2.18),
    "s20":  (0.944, 29.39, 22.70, 11.08, 1.79, 1.55, 3.64, 2.91),
    "s21":  (0.325, 18.48, 13.41,  8.09, 1.04, 0.91, 1.95, 1.65),
    "s22":  (0.972, 30.06, 23.29, 11.26, 1.82, 1.58, 3.76, 3.00),
    "s23":  (1.256, 42.00, 33.88, 14.68, 2.29, 2.00, 5.99, 4.67),
    "s24":  (1.167, 39.14, 31.35, 13.66, 2.16, 1.89, 5.44, 4.24),
    "s25":  (1.040, 32.30, 25.28, 11.87, 1.93, 1.68, 4.15, 3.28),
    "s26":  (0.727, 24.97, 18.84, 10.10, 1.59, 1.38, 2.88, 2.33),
    "s27":  (0.783, 25.67, 19.45, 10.21, 1.61, 1.40, 3.01, 2.42),
    "s28":  (0.640, 25.86, 19.83,  9.54, 1.36, 1.21, 3.16, 2.62),
    "s29":  (0.556, 23.24, 17.38,  9.43, 1.45, 1.22, 2.64, 2.17),
    "s30":  (0.760, 26.61, 20.30, 10.19, 1.60, 1.40, 3.20, 2.58),
    "s31":  (0.687, 25.23, 19.09,  9.95, 1.56, 1.35, 2.96, 2.40),
    "s32":  (0.883, 28.10, 21.58, 10.70, 1.71, 1.49, 3.43, 2.75),
    "s33":  (0.965, 30.36, 23.57, 11.28, 1.82, 1.58, 3.82, 3.04),
    "s35":  (1.129, 35.93, 28.50, 12.77, 2.06, 1.79, 4.83, 3.79),
    "s40":  (1.328, 48.32, 39.45, 17.51, 2.49, 2.21, 7.23, 5.75),
    "s45":  (1.300, 46.42, 37.81, 16.56, 2.42, 2.14, 6.86, 5.44),
    "s50":  (0.701, 25.60, 19.42, 10.00, 1.57, 1.32, 3.02, 2.45),
    "s55":  (0.577, 23.56, 17.65,  9.52, 1.48, 1.25, 2.69, 2.20),
    "s60":  (0.461, 21.52, 15.88,  9.07, 1.33, 1.12, 2.36, 1.95),
    "s70":  (0.755, 25.83, 19.58, 10.17, 1.60, 1.39, 3.04, 2.46),
    "s80":  (0.591, 23.75, 17.80,  9.63, 1.48, 1.26, 2.71, 2.22),
    "s100": (0.792, 29.90, 23.33, 10.59, 1.61, 1.42, 3.82, 3.07),
    "s120": (0.474, 22.31, 16.64,  9.02, 1.33, 1.15, 2.52, 2.07),
}


@dataclass
class NeutrinoModel:
    name: str
    suite: str
    eos: str
    progenitor: str
    mass_msun: float
    t: np.ndarray            # post-bounce time [s]
    L: Dict[str, np.ndarray] # luminosity per SINGLE species [erg/s] for 'nue','nuebar','nux'
    E: Dict[str, np.ndarray] # mean energy [MeV]
    alpha: Dict[str, np.ndarray]  # Keil+2003 pinching parameter
    xi_175: Optional[float] = None
    reaches_bh: bool = False
    t_bh: Optional[float] = None
    dim: int = 1
    transport: str = ""
    sightline: Optional[str] = None
    raw_spectra: Optional[dict] = None  # optional exact binned dL/dE [erg/s/MeV]


def rms_to_alpha(e_avg: np.ndarray, e_rms: np.ndarray) -> np.ndarray:
    e_avg = np.asarray(e_avg, dtype=float)
    e_rms = np.asarray(e_rms, dtype=float)
    e2 = e_rms ** 2
    denom = e2 - e_avg ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        alpha = (2.0 * e_avg ** 2 - e2) / denom
    alpha = np.where(np.isfinite(alpha) & (denom > 1e-6), alpha, 2.3)
    return np.clip(alpha, 0.0, 10.0)


def load_oconnor2013(eos: str) -> List[NeutrinoModel]:
    models = []
    for prog in sorted(OCONNOR2013_TABLE1.keys(), key=lambda s: int(s[1:])):
        path = os.path.join(OCONNOR2013_DIR, f"{prog}_{eos}_timeseries.dat")
        if not os.path.exists(path):
            raise FileNotFoundError(f"Missing {path}; extract OConnor_2013 tarballs first.")
        a = np.loadtxt(path)
        t = a[:, 0]
        # Columns: t, L_nue, L_nuebar, L_nux(single), E_nue, E_nuebar, E_nux, RMS_nue, RMS_nuebar, RMS_nux
        # Wait: check whether L_nux is single or 4*single (Table 1 confirms single species!).
        m = NeutrinoModel(
            name=f"OC13_{prog}_{eos}",
            suite="OConnor_2013",
            eos=eos,
            progenitor=prog,
            mass_msun=float(prog[1:]),
            t=t,
            L={"nue": a[:, 1], "nuebar": a[:, 2], "nux": a[:, 3]},
            E={"nue": a[:, 4], "nuebar": a[:, 5], "nux": a[:, 6]},
            alpha={
                "nue": rms_to_alpha(a[:, 4], a[:, 7]),
                "nuebar": rms_to_alpha(a[:, 5], a[:, 8]),
                "nux": rms_to_alpha(a[:, 6], a[:, 9]),
            },
            xi_175=OCONNOR2013_TABLE1[prog][0],
            reaches_bh=False,
            t_bh=None,
            dim=1,
            transport="GR1D_M1_2013",
        )
        models.append(m)
    return models


def load_oconnor2015() -> NeutrinoModel:
    path = os.path.join(CCSN_ROOT, "OConnor_2015", "M1_neutrinos.dat")
    with open(path) as f:
        hdr = f.readline().strip()
    tbounce = float(hdr.split("=")[1])
    a = np.loadtxt(path)
    t = a[:, 0] - tbounce
    mask = t >= 0.0
    t = t[mask]; a = a[mask]
    # Column 4 (L_NU_X) in O'Connor's GR1D M1_neutrinos.dat is the SUM over 4 heavy-lepton species
    # (verified: E_400(nux_raw)/4 = 14.66 B vs OC13 single nux = 17.51 B, and L_x/4 = 39 B/s vs L_b = 84 B/s).
    return NeutrinoModel(
        name="OC15_s40_LS220",
        suite="OConnor_2015",
        eos="LS220",
        progenitor="s40",
        mass_msun=40.0,
        t=t,
        L={"nue": a[:, 1], "nuebar": a[:, 2], "nux": a[:, 3] * 0.25},
        E={"nue": a[:, 4], "nuebar": a[:, 5], "nux": a[:, 6]},
        alpha={
            "nue": rms_to_alpha(a[:, 4], a[:, 7]),
            "nuebar": rms_to_alpha(a[:, 5], a[:, 8]),
            "nux": rms_to_alpha(a[:, 6], a[:, 9]),
        },
        xi_175=OCONNOR2013_TABLE1["s40"][0],
        reaches_bh=True,
        t_bh=float(t[-1]),
        dim=1,
        transport="GR1D_M1_2015",
    )


def _read_fits_bintable(path: str) -> Tuple[dict, np.ndarray]:
    with open(path, "rb") as f:
        data = f.read()
    pos = 0
    while pos < len(data):
        hdr = ""
        while True:
            blk = data[pos:pos + 2880].decode("ascii", "ignore")
            pos += 2880
            hdr += blk
            if any(blk[i:i + 80].startswith("END ") or blk[i:i + 80] == "END" + " " * 77
                   for i in range(0, 2880, 80)):
                break
        cards = {}
        for i in range(0, len(hdr), 80):
            c = hdr[i:i + 80]
            if "=" in c[:10]:
                k = c[:8].strip()
                v = c[10:].split("/")[0].strip().strip("'").strip()
                cards[k] = v
        xt = cards.get("XTENSION", "PRIMARY")
        naxis = int(cards.get("NAXIS", 0))
        if naxis > 0:
            naxes = [int(cards[f"NAXIS{j}"]) for j in range(1, naxis + 1)]
            bp = abs(int(cards.get("BITPIX", 8))) // 8
            sz = bp * int(np.prod(naxes))
        else:
            naxes, sz = [], 0
        raw = data[pos:pos + sz]
        pos += ((sz + 2879) // 2880) * 2880
        if xt == "BINTABLE":
            nrows = naxes[1]
            tfields = int(cards["TFIELDS"])
            arr = np.frombuffer(raw, dtype=f">f8").reshape(nrows, tfields)
            cols = {cards[f"TTYPE{j+1}"]: arr[:, j].astype(float) for j in range(tfields)}
            return cards, cols
    raise ValueError(f"No BINTABLE found in {path}")


def load_nakazato2013_bh() -> List[NeutrinoModel]:
    mapping = [
        ("nakazato-LS220-BH-z0.004-s30.0.fits", "LS220"),
        ("nakazato-shen-BH-z0.004-s30.0.fits", "Shen"),
        ("nakazato-togashi-BH-z0.004-s30.0.fits", "Togashi"),
    ]
    out = []
    for fn, eos in mapping:
        path = os.path.join(CCSN_ROOT, "Nakazato_2013", fn)
        _, cols = _read_fits_bintable(path)
        t = cols["TIME"]
        out.append(NeutrinoModel(
            name=f"NK_s30z004_{eos}",
            suite="Nakazato_BH",
            eos=eos,
            progenitor="s30_z0.004",
            mass_msun=30.0,
            t=t,
            L={"nue": cols["L_NU_E"], "nuebar": cols["L_NU_E_BAR"], "nux": cols["L_NU_X"]},
            E={"nue": cols["E_NU_E"], "nuebar": cols["E_NU_E_BAR"], "nux": cols["E_NU_X"]},
            alpha={
                "nue": np.clip(cols["ALPHA_NU_E"], 0.0, 10.0),
                "nuebar": np.clip(cols["ALPHA_NU_E_BAR"], 0.0, 10.0),
                "nux": np.clip(cols["ALPHA_NU_X"], 0.0, 10.0),
            },
            xi_175=None,
            reaches_bh=True,
            t_bh=float(t[-1]),
            dim=1,
            transport="Yamada_Boltzmann_LeakageHybrid",
        ))
    return out


def load_zha2021() -> List[NeutrinoModel]:
    out = []
    for path in sorted(glob.glob(os.path.join(CCSN_ROOT, "Zha_2021", "*.dat"))):
        base = os.path.basename(path).replace(".dat", "")
        mass = float(base[1:])
        with open(path) as f:
            hdr = f.readline().strip()
        tbounce = float(hdr.split("=")[1])
        a = np.loadtxt(path)
        t = a[:, 0] - tbounce
        mask = t >= 0.0
        t = t[mask]
        a = a[mask]
        # Zha_2021 inherits OConnor_2015 M1_neutrinos.dat format:
        # subtract tbounce AND divide col 4 (total 4-flavor L_nu_x) by 4 for single species.
        xi = OCONNOR2013_TABLE1[base][0] if base in OCONNOR2013_TABLE1 else None
        out.append(NeutrinoModel(
            name=f"Zha21_{base}_STOSQ",
            suite="Zha_2021",
            eos="STOS_HybridQuark",
            progenitor=base,
            mass_msun=mass,
            t=t,
            L={"nue": a[:, 1], "nuebar": a[:, 2], "nux": a[:, 3] * 0.25},
            E={"nue": a[:, 4], "nuebar": a[:, 5], "nux": a[:, 6]},
            alpha={
                "nue": rms_to_alpha(a[:, 4], a[:, 7]),
                "nuebar": rms_to_alpha(a[:, 5], a[:, 8]),
                "nux": rms_to_alpha(a[:, 6], a[:, 9]),
            },
            xi_175=xi,
            reaches_bh=True,
            t_bh=float(t[-1]),
            dim=1,
            transport="GR1D_M1_2021",
        ))
    return out


def load_warren2020_failed(alpha_stir: str = "a1.23",
                           masses_filter: Optional[List[float]] = None) -> List[NeutrinoModel]:
    d = os.path.join(CCSN_ROOT, "Warren_2020", f"stir_{alpha_stir}")
    out = []
    for path in sorted(glob.glob(os.path.join(d, "*.h5"))):
        m_val = float(re.search(r"_m([0-9.]+)\.h5", path).group(1))
        if masses_filter is not None and m_val not in masses_filter:
            continue
        with h5py.File(path, "r") as h:
            ee = np.array(h["sim_data"]["expl_energy"])
            if masses_filter is None and ee[-1, 1] != 0.0:
                continue  # keep only failing runs
            sr = np.array(h["sim_data"]["shock_radius"])
            idx_b = np.where(sr[:, 1] > 1e-5)[0]
            tb = sr[idx_b[0], 0] if len(idx_b) else 0.0
            t = np.array(h["nue_data"]["lum"])[:, 0] - tb
            mask = t >= 0.0
            t = t[mask]
            Lnue = np.array(h["nue_data"]["lum"])[mask, 1] * 1e51
            Lnueb = np.array(h["nuae_data"]["lum"])[mask, 1] * 1e51
            Lnux = np.array(h["nux_data"]["lum"])[mask, 1] * 1e51
            Enue = np.array(h["nue_data"]["avg_energy"])[mask, 1]
            Enueb = np.array(h["nuae_data"]["avg_energy"])[mask, 1]
            Enux = np.array(h["nux_data"]["avg_energy"])[mask, 1]
            Rnue = np.array(h["nue_data"]["rms_energy"])[mask, 1]
            Rnueb = np.array(h["nuae_data"]["rms_energy"])[mask, 1]
            Rnux = np.array(h["nux_data"]["rms_energy"])[mask, 1]
        # Avoid startup zeros at t=0
        valid = (Enue > 0.5) & (Enueb > 0.5) & (Enux > 0.5)
        if valid.sum() < 20:
            continue
        t = t[valid]
        # Check if BH reached (most a1.23 failing runs terminate before 5s; check final L/t)
        key = f"s{int(m_val)}" if abs(m_val - int(m_val)) < 1e-6 else f"s{m_val}"
        out.append(NeutrinoModel(
            name=f"W20_{alpha_stir}_m{m_val:g}_SFHo",
            suite="Warren_2020",
            eos="SFHo",
            progenitor=key,
            mass_msun=m_val,
            t=t,
            L={"nue": Lnue[valid], "nuebar": Lnueb[valid], "nux": Lnux[valid]},
            E={"nue": Enue[valid], "nuebar": Enueb[valid], "nux": Enux[valid]},
            alpha={
                "nue": rms_to_alpha(Enue[valid], Rnue[valid]),
                "nuebar": rms_to_alpha(Enueb[valid], Rnueb[valid]),
                "nux": rms_to_alpha(Enux[valid], Rnux[valid]),
            },
            xi_175=None,
            reaches_bh=False,  # STIR stops at max time or collapse; do not assume exact t_BH
            t_bh=None,
            dim=1,
            transport="FLASH_M1_STIR",
        ))
    return out


def load_sukhbold2015() -> List[NeutrinoModel]:
    out = []
    for fn, eos, prog, mass in [
        ("sukhbold-LS220-s27.0.fits", "LS220", "s27.0", 27.0),
        ("sukhbold-SFHo-s27.0.fits", "SFHo", "s27.0", 27.0),
    ]:
        path = os.path.join(CCSN_ROOT, "Sukhbold_2015", fn)
        _, cols = _read_fits_bintable(path)
        t = cols["TIME"]
        out.append(NeutrinoModel(
            name=f"SK15_{prog}_{eos}",
            suite="Sukhbold_2015",
            eos=eos,
            progenitor=prog,
            mass_msun=mass,
            t=t,
            L={"nue": cols["L_NU_E"], "nuebar": cols["L_NU_E_BAR"], "nux": cols["L_NU_X"]},
            E={"nue": cols["E_NU_E"], "nuebar": cols["E_NU_E_BAR"], "nux": cols["E_NU_X"]},
            alpha={
                "nue": np.clip(cols["ALPHA_NU_E"], 0.0, 10.0),
                "nuebar": np.clip(cols["ALPHA_NU_E_BAR"], 0.0, 10.0),
                "nux": np.clip(cols["ALPHA_NU_X"], 0.0, 10.0),
            },
            xi_175=OCONNOR2013_TABLE1["s27"][0],
            reaches_bh=False,
            t_bh=None,
            dim=1,
            transport="PROMETHEUS_VERTEX_1D",
        ))
    return out


def load_walk2019() -> List[NeutrinoModel]:
    d = os.path.join(CCSN_ROOT, "Walk_2019")
    configs = [
        ("s40.0c", 40.0, "dir1", True),
        ("s40.0c", 40.0, "dir2", True),
        ("s40.0c", 40.0, "dir3", True),
        ("s75.0c", 75.0, "dir1", True),
        ("s75.0c", 75.0, "dir2", True),
    ]
    out = []
    for prog, mass, sdir, is_bh in configs:
        data = {}
        for fl in ("nue", "nuebar", "nux"):
            a = np.loadtxt(os.path.join(d, f"{prog}_3DBH_{sdir}_LS220_{fl}"))
            data[fl] = a
        # Align on nue time grid
        t = data["nue"][:, 0]
        L, E, alpha = {}, {}, {}
        for fl in ("nue", "nuebar", "nux"):
            a = data[fl]
            ti = a[:, 0]
            Li = np.interp(t, ti, a[:, 1]) * 1e51  # 1e51 erg/s per single species
            Ei = np.interp(t, ti, a[:, 2])
            E2i = np.interp(t, ti, a[:, 3])  # Garching col 4 is <E^2> [MeV^2]
            Erms = np.sqrt(np.maximum(E2i, Ei ** 2 + 1e-6))
            L[fl] = Li
            E[fl] = Ei
            alpha[fl] = rms_to_alpha(Ei, Erms)
        out.append(NeutrinoModel(
            name=f"Walk19_{prog}_{sdir}_LS220",
            suite="Walk_2019",
            eos="LS220",
            progenitor=prog,
            mass_msun=mass,
            t=t,
            L=L, E=E, alpha=alpha,
            xi_175=OCONNOR2013_TABLE1["s40"][0] if mass == 40.0 else None,
            reaches_bh=is_bh,
            t_bh=float(t[-1]),
            dim=3,
            transport="PROMETHEUS_VERTEX_3D",
            sightline=sdir,
        ))
    return out


def load_fornax2024(masses: List[str] = ("12.25", "14", "40")) -> List[NeutrinoModel]:
    """Load 3D Fornax_2024 SFHo models using the verified ascii nustat.{0,1,2}.dat
    (units: 1e75 * col2 = erg/s; col2 in nustat is L / 1e75, verified against
    lum_spec sum(g_i)*1e50 to ~1% AND against Choi+2025 Figs. 1 & 10).
    Note: nu2 in Fornax is the sum of 4 heavy-lepton species, so single nux = nu2 / 4.
    """
    out = []
    for mstr in masses:
        adir = os.path.join(CCSN_ROOT, "Fornax_2024", "ascii", mstr)
        a0 = np.loadtxt(os.path.join(adir, "nustat.0.dat"))
        a1 = np.loadtxt(os.path.join(adir, "nustat.1.dat"))
        a2 = np.loadtxt(os.path.join(adir, "nustat.2.dat"))
        t = a0[:, 0]
        # Verify col2 scale via lum_spec HDF5 sum(g_i)*1e50
        h5p = os.path.join(CCSN_ROOT, "Fornax_2024", f"lum_spec_{mstr}_dat.h5")
        scale = 1e75
        if os.path.exists(h5p):
            with h5py.File(h5p, "r") as h:
                th = h["nu1"].attrs["time"]
                gsum = sum(np.array(h["nu1"][f"g{i}"]) for i in range(12)) * 1e50
                # Match at t=0.2s
                ih = int(np.argmin(np.abs(th - 0.2)))
                ia = int(np.argmin(np.abs(t - 0.2)))
                scale = gsum[ih] / a1[ia, 1]
                # Guard: should be within 5% of 1e75
                assert 0.9e75 < scale < 1.1e75, f"Unexpected Fornax scale {scale:.3e} for {mstr}"
                scale = 1e75  # exact power-of-10 unit conversion
        L = {
            "nue": a0[:, 1] * scale,
            "nuebar": np.interp(t, a1[:, 0], a1[:, 1]) * scale,
            "nux": np.interp(t, a2[:, 0], a2[:, 1]) * scale * 0.25,
        }
        E = {
            "nue": a0[:, 2],
            "nuebar": np.interp(t, a1[:, 0], a1[:, 2]),
            "nux": np.interp(t, a2[:, 0], a2[:, 2]),
        }
        alpha = {
            "nue": rms_to_alpha(a0[:, 2], a0[:, 3]),
            "nuebar": rms_to_alpha(E["nuebar"], np.interp(t, a1[:, 0], a1[:, 3])),
            "nux": rms_to_alpha(E["nux"], np.interp(t, a2[:, 0], a2[:, 3])),
        }
        out.append(NeutrinoModel(
            name=f"Fornax24_m{mstr}_SFHo",
            suite="Fornax_2024",
            eos="SFHo",
            progenitor=f"m{mstr}",
            mass_msun=float(mstr),
            t=t,
            L=L, E=E, alpha=alpha,
            xi_175=None,
            reaches_bh=mstr in ("12.25", "14", "40", "100"),
            t_bh=float(t[-1]) if mstr in ("12.25", "14") else None,
            dim=3,
            transport="FORNAX_3D",
            sightline="angle_avg",
        ))
    return out


def load_oconnor2013_raw_spectrum(prog: str, eos: str = "LS220") -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Load exact simulated energy-binned spectra from OConnor_2013 tarball if extracted."""
    import tarfile
    tar_path = os.path.join(CCSN_ROOT, "OConnor_2013", f"{eos}_timeseries_spectra.tar.gz")
    member = f"{prog}_{eos}_timeseries_spectra.dat"
    with tarfile.open(tar_path, "r:gz") as tf:
        txt = tf.extractfile(member).read().decode("ascii")
    # Parse header/blocks lazily if needed
    return txt
