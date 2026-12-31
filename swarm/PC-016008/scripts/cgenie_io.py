"""Reusable I/O, grid, restart-parser, and branch-runner utilities for cGENIE (worbe2, 36x36x8)."""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

REPO = Path.cwd().resolve()
CGENIE_ROOT = REPO / ".tmp" / "cgenie"
CGENIE_EXE = CGENIE_ROOT / "cgenie.muffin" / "genie-main" / "genie.exe"
GOLD_INPUT = CGENIE_ROOT / "cgenie.muffin" / "genie-goldstein" / "data" / "input"
EMBM_INPUT = CGENIE_ROOT / "cgenie.muffin" / "genie-embm" / "data" / "input"
SIC_INPUT = CGENIE_ROOT / "cgenie.muffin" / "genie-goldsteinseaice" / "data" / "input"

IMAX, JMAX, KMAX = 36, 36, 8
SALN0 = 34.9
R_EARTH = 6.37e6
S0_NOM = 1368.0
DELF2X = 5.77
CO2_PI = 278.0
OBLIQUITY_SIN = 0.397789


def load_worbe2_grid() -> Dict[str, np.ndarray]:
    """Load worbe2 bathymetry (k1, 1-indexed) and compute equal-area sin(lat) grid & basin masks."""
    raw = np.loadtxt(GOLD_INPUT / "worbe2.k1", dtype=int)
    # File has (jmax+2) rows x (imax+2) cols with ghost cells; top row is north (j=37), bottom is south (j=0)
    assert raw.shape == (JMAX + 2, IMAX + 2), f"Unexpected k1 shape {raw.shape}"
    # Row 1..36 corresponds to j=36..1 (reversed)
    k1 = raw[1 : JMAX + 1, 1 : IMAX + 1][::-1, :].copy()  # shape (j, i) with j=0..35 south->north
    # Also read basin mask from worbe2.k1? Check initialise_goldstein.F; worbe2 uses hardcoded or bmask
    ds = 2.0 / JMAX
    dphi = 2.0 * np.pi / IMAX
    s = np.linspace(-1.0 + ds / 2.0, 1.0 - ds / 2.0, JMAX)
    sv = np.linspace(-1.0 + ds, 1.0, JMAX)
    lat = np.degrees(np.arcsin(s))
    c = np.sqrt(1.0 - s**2)
    cv = np.sqrt(np.maximum(0.0, 1.0 - sv**2))
    asurf = R_EARTH**2 * ds * dphi * np.ones(JMAX)  # equal-area cells!

    # Vertical grid (par_dsc = 5000 m, par_dk = 0, ez0 = 0.1 default in cGENIE)
    ez0 = 0.1
    dsc = 5000.0
    z1 = ez0 * ((1.0 + 1.0 / ez0) ** (1.0 / KMAX) - 1.0)
    dz = np.zeros(KMAX)
    zw = np.zeros(KMAX)
    zro = np.zeros(KMAX)
    tv1 = 0.0
    for k in range(1, KMAX + 1):
        tv2 = -ez0 * ((1.0 + z1 / ez0) ** (k - 1) - 1.0)
        tv3 = -ez0 * ((1.0 + z1 / ez0) ** k - 1.0)
        dz[KMAX - k] = tv2 - tv3  # positive thickness (nondim)
        zw[KMAX - k] = tv3
        zro[KMAX - k] = 0.5 * (tv2 + tv3)
        tv1 += dz[KMAX - k]
    dz_m = dz * dsc
    depth_mid_m = -zro * dsc  # positive downward, k=7 is surface, k=0 is deepest

    # Annual-mean insolation weight & climatological albedo (flag_ents=.false.)
    obl = np.arcsin(OBLIQUITY_SIN)
    th = np.linspace(0.0, 2.0 * np.pi, 3600, endpoint=False)
    sind = np.sin(obl) * np.sin(th)
    sol_norm = np.zeros(JMAX)
    for j in range(JMAX):
        ss = sind * s[j]
        cc = np.sqrt(1.0 - sind**2) * c[j]
        tt = np.clip(ss / cc, -1.0, 1.0)
        day = np.arccos(-tt)
        sol_norm[j] = np.mean((1.0 / np.pi) * (ss * day + cc * np.sin(day)))
    albcl = 0.20 + 0.36 * 0.5 * (1.0 - np.cos(2.0 * np.arcsin(s)))
    eff_coalb = float(np.mean(sol_norm * (1.0 - albcl)))  # exact dF_SW / dS0 (ice-free)

    # Derive basin indices ips, ipf, ias, iaf, jsf using initialise_goldstein.F:858-920
    ips = np.zeros(JMAX, dtype=int)
    ipf = np.zeros(JMAX, dtype=int)
    ias = np.zeros(JMAX, dtype=int)
    iaf = np.zeros(JMAX, dtype=int)
    ias_top = round(IMAX * 24.0 / 36.0) - 1  # 0-indexed: 23
    ips_top = round(IMAX * 10.0 / 36.0) - 1  # 0-indexed: 9
    jsf = 0  # 0-indexed equivalent of 1-indexed jsf=1
    for j in range(JMAX):  # south to north
        ips[j] = ips_top
        ipf[j] = ips_top
        ias[j] = round(IMAX * 20.0 / 36.0) - 1 if (j + 1 == 35) else ias_top
        iaf[j] = ias_top
        for _ in range(IMAX):
            if k1[j, (ips[j] - 1) % IMAX] <= KMAX:
                ips[j] = (ips[j] - 1) % IMAX
            if k1[j, (ipf[j] + 1) % IMAX] <= KMAX:
                ipf[j] = (ipf[j] + 1) % IMAX
            if k1[j, (ias[j] - 1) % IMAX] <= KMAX:
                ias[j] = (ias[j] - 1) % IMAX
            if k1[j, (iaf[j] + 1) % IMAX] <= KMAX:
                iaf[j] = (iaf[j] + 1) % IMAX
        if j + 1 <= JMAX // 2:
            if ias[j] >= iaf[j] or ips[j] >= ipf[j]:
                jsf = j
    # Arctic all Atlantic; Southern tip of Greenland out of Pacific
    ips[35], ipf[35], ias[35], iaf[35] = 0, -1, 0, IMAX - 1
    ips[34], ipf[34] = 0, -1

    wet = k1 <= KMAX
    atl_mask = np.zeros_like(wet)
    for j in range(jsf + 1, JMAX):
        if ias[j] <= iaf[j]:
            atl_mask[j, ias[j] : iaf[j] + 1] = wet[j, ias[j] : iaf[j] + 1]
        else:
            atl_mask[j, ias[j] :] = wet[j, ias[j] :]
            atl_mask[j, : iaf[j] + 1] = wet[j, : iaf[j] + 1]
    return {
        "k1": k1,
        "wet": wet,
        "atl_mask": atl_mask,
        "ips": ips,
        "ipf": ipf,
        "ias": ias,
        "iaf": iaf,
        "jsf": np.array(jsf),
        "ds": np.array(ds),
        "dphi": np.array(dphi),
        "s": s,
        "lat": lat,
        "c": c,
        "cv": cv,
        "asurf": asurf,
        "dz": dz,
        "dz_m": dz_m,
        "depth_mid_m": depth_mid_m,
        "sol_norm": sol_norm,
        "albcl": albcl,
        "eff_coalb": np.array(eff_coalb),
    }


def co2_to_rf(co2_ppm: float | np.ndarray, co2_pi: float = CO2_PI, delf2x: float = DELF2X) -> float | np.ndarray:
    """Exact cGENIE CO2 radiative forcing (W/m2) from surflux.F:816."""
    return delf2x * np.log(np.asarray(co2_ppm) / co2_pi)


def srm_rf_to_solar(df_srm_wm2: float, eff_coalb: float = 0.175743) -> float:
    """Convert target planetary-mean SW forcing (W/m2, negative for cooling) to cGENIE solar constant S0."""
    return S0_NOM + df_srm_wm2 / eff_coalb


def _read_fortran_floats(path: Path) -> np.ndarray:
    """Parse 1-per-line Fortran e24.15 floats, fixing dropped 'E' in 3-digit exponents."""
    pat = re.compile(r"([0-9])([+-][0-9]{3})$")
    vals: List[float] = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            s = pat.sub(r"\1E\2", s)
            vals.append(float(s))
    return np.asarray(vals, dtype=float)


def parse_restart(rst_dir: Path, tag: str = "rst.1") -> Dict[str, np.ndarray]:
    """Read ASCII restart files from goldstein/embm/goldsteinseaice under rst_dir."""
    g_vals = _read_fortran_floats(rst_dir / "goldstein" / tag)
    n_g = 4 * KMAX * IMAX * JMAX
    if g_vals.size != n_g:
        raise ValueError(f"Expected {n_g} goldstein values in {rst_dir}/goldstein/{tag}, got {g_vals.size}")
    g = g_vals.reshape((4, KMAX, IMAX, JMAX), order="F")
    T = np.transpose(g[0], (2, 1, 0))  # (j, i, k)
    S = np.transpose(g[1], (2, 1, 0)) + SALN0  # (j, i, k)
    u = np.transpose(g[2], (2, 1, 0))
    v = np.transpose(g[3], (2, 1, 0))

    e_vals = _read_fortran_floats(rst_dir / "embm" / tag)
    n_e = 2 * IMAX * JMAX
    if e_vals.size != n_e:
        raise ValueError(f"Expected {n_e} embm values, got {e_vals.size}")
    e = e_vals.reshape((2, IMAX, JMAX), order="F")
    airt = e[0].T  # (j, i)
    q = e[1].T

    s_vals = _read_fortran_floats(rst_dir / "goldsteinseaice" / tag)
    n_s = 4 * IMAX * JMAX
    if s_vals.size != n_s:
        raise ValueError(f"Expected {n_s} seaice values, got {s_vals.size}")
    idx = 2 * IMAX * JMAX
    varice = s_vals[:idx].reshape((2, IMAX, JMAX), order="F")
    sich = varice[0].T  # (j, i) thickness (m)
    sica = varice[1].T  # (j, i) area fraction
    tice = s_vals[idx : idx + IMAX * JMAX].reshape((IMAX, JMAX), order="F").T
    albice = s_vals[idx + IMAX * JMAX :].reshape((IMAX, JMAX), order="F").T
    return {"T": T, "S": S, "u": u, "v": v, "airt": airt, "q": q, "sich": sich, "sica": sica, "tice": tice, "albice": albice}


def set_namelist_val(text: str, key: str, val_str: str) -> str:
    """Replace key=..., inside Fortran namelist text (preserving trailing comma)."""
    pat = rf"(\b{re.escape(key)}\s*=\s*)([^,\n]+)"
    new_text, n = re.subn(pat, rf"\g<1>{val_str}", text)
    if n == 0:
        raise KeyError(f"Namelist key {key!r} not found")
    return new_text


def write_forcings_dat(path: Path, years: Sequence[int], co2_ppm: Sequence[float], solar: Sequence[float]) -> None:
    """Write cGENIE surflux.F forcings.dat: header line + 'yr co2lev vol aero solar' per year."""
    with open(path, "w") as f:
        f.write("yr co2lev vol aero solar\n")
        for yr, c, s in zip(years, co2_ppm, solar):
            f.write(f"{int(yr)} {float(c):.6f} 0.0 0.0 {float(s):.6f}\n")


def setup_branch_run(
    run_dir: Path,
    template_dir: Path,
    restart_dir: Path,
    restart_tag: str,
    n_years: int,
    co2_ppm: Sequence[float],
    solar: Sequence[float],
    nyear: int = 96,
    itstp_years: float = 5.0,
    iwstp_years: Optional[float] = None,
    scl_fwf: Optional[float] = None,
    extra1_scale: Optional[float] = None,
    extra1_override: Optional[Tuple[float, float, float]] = None,
    hosing: float = 0.0,
    nyears_hosing: int = 0,
    use_forc: bool = True,
    delf2x: Optional[float] = None,
    timepptn: Optional[float] = None,
    opt_freeze: Optional[bool] = None,
    exe_path: Optional[Path] = None,
) -> Path:
    """Create an isolated cGENIE branch run directory sharing genie.exe and pointing to restart_dir."""
    if run_dir.exists():
        shutil.rmtree(run_dir)
    for sub in ["main", "embm", "goldstein", "goldsteinseaice", "restart_in", "biogem", "atchem", "sedgem", "rokgem", "gemlite", "ecogem", "ents", "ocnlite", "goldlite", "plasim"]:
        (run_dir / sub).mkdir(parents=True, exist_ok=True)

    # Copy restart files into ./restart_in/
    for comp in ["embm", "goldstein", "goldsteinseaice"]:
        src = restart_dir / comp / restart_tag
        if not src.exists():
            raise FileNotFoundError(f"Missing restart file: {src}")
        shutil.copy2(src, run_dir / "restart_in" / f"{comp}_{restart_tag}")
    # cGENIE expects rstdir_name//lin inside each component's rstdir_name, so give one folder per component or shared!
    # Wait: goldstein/embm/goldsteinseaice all write rst.1 with the SAME filename! Keep separate subdirs.
    shutil.rmtree(run_dir / "restart_in")
    for comp in ["embm", "goldstein", "goldsteinseaice"]:
        d = run_dir / "restart_in" / comp
        d.mkdir(parents=True, exist_ok=True)
        shutil.copy2(restart_dir / comp / restart_tag, d / restart_tag)

    # Symlink genie.exe and short input dirs (avoids Fortran character-length truncation!)
    os.symlink(exe_path.resolve() if exe_path is not None else CGENIE_EXE, run_dir / "genie.exe")
    os.symlink(GOLD_INPUT, run_dir / "inp_gold")
    os.symlink(EMBM_INPUT, run_dir / "inp_embm")
    os.symlink(SIC_INPUT, run_dir / "inp_sic")

    # Copy data files from template
    for fn in ["data_GOLD", "data_EMBM", "data_goldSIC", "data_GEM", "data_genie"]:
        shutil.copy2(template_dir / fn, run_dir / fn)

    kocn_loop = 5
    steps_per_year_atm = nyear * kocn_loop
    koverall_total = int(round(n_years * steps_per_year_atm))
    itstp = max(1, int(round(itstp_years * nyear)))
    iwstp = int(round((iwstp_years if iwstp_years is not None else n_years) * nyear))
    if iwstp < nyear:
        iwstp = nyear
    genie_dt = (365.25 * 86400.0) / steps_per_year_atm

    # Write forcings.dat inside ./restart_in/embm/ (note trailing slash in rstdir_name!)
    assert len(co2_ppm) == n_years and len(solar) == n_years, "co2/solar length must equal n_years"
    write_forcings_dat(run_dir / "restart_in" / "embm" / "forcings.dat", range(1, n_years + 1), co2_ppm, solar)

    # data_genie
    dg = (run_dir / "data_genie").read_text()
    dg = set_namelist_val(dg, "koverall_total", str(koverall_total))
    dg = set_namelist_val(dg, "genie_timestep", f"{genie_dt:.16f}")
    dg = set_namelist_val(dg, "dt_write", str(max(steps_per_year_atm, iwstp * kocn_loop)))
    (run_dir / "data_genie").write_text(dg)

    # data_GOLD
    gold = (run_dir / "data_GOLD").read_text()
    for k, v in [
        ("indir_name", '"./inp_gold/"'),
        ("rstdir_name", '"./restart_in/goldstein/"'),
        ("ans", '"y"'),
        ("lin", f'"{restart_tag}"'),
        ("lout", '"rst"'),
        ("nyear", str(nyear)),
        ("itstp", str(itstp)),
        ("iwstp", str(iwstp)),
        ("npstp", str(koverall_total)),
        ("ianav", str(koverall_total)),
        ("hosing", f"{hosing:.6f}"),
        ("nyears_hosing", str(int(nyears_hosing))),
        ("debug_loop", ".true."),
        ("netout", '"n"'),
        ("ascout", '"y"'),
    ]:
        gold = set_namelist_val(gold, k, v)
    (run_dir / "data_GOLD").write_text(gold)

    # data_EMBM
    embm = (run_dir / "data_EMBM").read_text()
    for k, v in [
        ("indir_name", '"./inp_embm/"'),
        ("rstdir_name", '"./restart_in/embm/"'),
        ("ans", '"y"'),
        ("lin", f'"{restart_tag}"'),
        ("lout", '"rst"'),
        ("nyear", str(nyear)),
        ("itstp", str(itstp)),
        ("iwstp", str(iwstp)),
        ("npstp", str(koverall_total)),
        ("ianav", str(koverall_total)),
        ("atchem_radfor", '"n"'),
        ("useforc", ".true." if use_forc else ".false."),
        ("forcname", '"forcings.dat"'),
        ("debug_loop", ".true."),
        ("netout", '"n"'),
        ("ascout", '"y"'),
    ]:
        embm = set_namelist_val(embm, k, v)
    if delf2x is not None:
        embm = set_namelist_val(embm, "delf2x", f"{delf2x:.6f}")
    if timepptn is not None:
        embm = set_namelist_val(embm, "timepptn", f"{timepptn:.6f}")
    if opt_freeze is not None:
        embm = set_namelist_val(embm, "opt_freeze", ".true." if opt_freeze else ".false.")
    if scl_fwf is not None:
        embm = set_namelist_val(embm, "scl_fwf", f"{scl_fwf:.6f}")
    if extra1_override is not None:
        embm = set_namelist_val(embm, "extra1a", f"{extra1_override[0]:.8e}")
        embm = set_namelist_val(embm, "extra1b", f"{extra1_override[1]:.8e}")
        embm = set_namelist_val(embm, "extra1c", f"{extra1_override[2]:.8e}")
    elif extra1_scale is not None:
        for ek in ["extra1a", "extra1b", "extra1c"]:
            m = re.search(rf"\b{ek}\s*=\s*([^,\n]+)", embm)
            cur = float(m.group(1).replace("D", "E").replace("d", "e"))
            embm = set_namelist_val(embm, ek, f"{cur * extra1_scale:.8e}")
    (run_dir / "data_EMBM").write_text(embm)

    # data_goldSIC
    sic = (run_dir / "data_goldSIC").read_text()
    for k, v in [
        ("indir_name", '"./inp_sic/"'),
        ("rstdir_name", '"./restart_in/goldsteinseaice/"'),
        ("ans", '"y"'),
        ("lin", f'"{restart_tag}"'),
        ("lout", '"rst"'),
        ("nyear", str(nyear)),
        ("itstp", str(itstp)),
        ("iwstp", str(iwstp)),
        ("npstp", str(koverall_total)),
        ("ianav", str(koverall_total)),
        ("debug_loop", ".true."),
        ("netout", '"n"'),
        ("ascout", '"y"'),
    ]:
        sic = set_namelist_val(sic, k, v)
    (run_dir / "data_goldSIC").write_text(sic)
    return run_dir


def run_cgenie(run_dir: Path, timeout_s: int = 1800) -> Tuple[int, float]:
    """Run genie.exe inside run_dir with single-thread env; return (returncode, elapsed_s)."""
    env = os.environ.copy()
    env.update({
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "NUMEXPR_NUM_THREADS": "1",
    })
    t0 = time.time()
    with open(run_dir / "run.log", "w") as logf:
        proc = subprocess.run(["./genie.exe"], cwd=str(run_dir), env=env, stdout=logf, stderr=subprocess.STDOUT, timeout=timeout_s)
    log_txt = (run_dir / "run.log").read_text(errors="replace")
    rc = proc.returncode
    if rc == 0 and ("ERROR:" in log_txt or "forrtl:" in log_txt or "segmentation fault" in log_txt.lower()):
        rc = 99
    return rc, time.time() - t0


def _read_table_skip_comments(path: Path) -> np.ndarray:
    rows: List[List[float]] = []
    if not path.exists():
        return np.empty((0, 0))
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("%") or s.startswith("#"):
                continue
            try:
                rows.append([float(x) for x in s.split()])
            except ValueError:
                continue
    if not rows:
        return np.empty((0, 0))
    # Keep only rows matching modal length (in case rst.flux has area header row of same length 11)
    n = len(rows[-1])
    rows = [r for r in rows if len(r) == n]
    return np.asarray(rows, dtype=float)


def parse_timeseries(run_dir: Path, lout: str = "rst") -> Dict[str, np.ndarray]:
    """Parse all compact ASCII time series emitted by cGENIE."""
    out: Dict[str, np.ndarray] = {}
    opsit = _read_table_skip_comments(run_dir / "goldstein" / f"{lout}.opsit")
    if opsit.size:
        out["yr"] = opsit[:, 0]
        out["pac_min"] = opsit[:, 1]
        out["pac_max"] = opsit[:, 2]
        out["atl_min"] = opsit[:, 3]
        out["atl_max"] = opsit[:, 4]
        out["atl_jmax"] = opsit[:, 5]
        out["atl_kmax"] = opsit[:, 6]

    flux = _read_table_skip_comments(run_dir / "goldstein" / f"{lout}.flux")
    if flux.size:
        if flux[0, 0] == 0.0:
            out["basin_area_m2"] = flux[0, 1:6]  # Global, Atl, Pac, Ind, Sou
            flux = flux[1:]
        out["flux_yr"] = flux[:, 0]
        out["fw_glob_sv"] = flux[:, 1]
        out["fw_atl_sv"] = flux[:, 2]
        out["fw_pac_sv"] = flux[:, 3]
        out["fw_ind_sv"] = flux[:, 4]
        out["fw_sou_sv"] = flux[:, 5]
        out["hf_glob_pw"] = flux[:, 6]
        out["hf_atl_pw"] = flux[:, 7]
        out["hf_pac_pw"] = flux[:, 8]
        out["hf_ind_pw"] = flux[:, 9]
        out["hf_sou_pw"] = flux[:, 10]
        if "basin_area_m2" in out and out["basin_area_m2"][1] > 0:
            out["hf_atl_wm2"] = out["hf_atl_pw"] * 1e15 / out["basin_area_m2"][1]
            out["hf_glob_wm2"] = out["hf_glob_pw"] * 1e15 / out["basin_area_m2"][0]

    for key, fname in [("t", f"{lout}.t"), ("s", f"{lout}.s")]:
        arr = _read_table_skip_comments(run_dir / "goldstein" / fname)
        if arr.size:
            # diag2 order: cols 1..4 deep Pac,Atl,Ind,Sou; 5..8 upper Pac,Atl,Ind,Sou; 9 avn; 10 avs
            out[f"{key}_yr"] = arr[:, 0]
            out[f"{key}_atl_deep"] = arr[:, 2]
            out[f"{key}_atl_upper"] = arr[:, 6]
            out[f"{key}_pac_deep"] = arr[:, 1]
            out[f"{key}_pac_upper"] = arr[:, 5]
            out[f"{key}_sou_upper"] = arr[:, 8]
            out[f"{key}_avn"] = arr[:, 9]
            out[f"{key}_avs"] = arr[:, 10]

    airt = _read_table_skip_comments(run_dir / "embm" / f"{lout}.airt")
    if airt.size:
        out["airt_yr"] = airt[:, 0]
        out["sat_nh"] = airt[:, 1]
        out["sat_sh"] = airt[:, 2]
        out["sat_max"] = airt[:, 3]
        out["sat_min"] = airt[:, 6]

    sic = _read_table_skip_comments(run_dir / "goldsteinseaice" / f"{lout}.sic")
    if sic.size:
        out["sic_yr"] = sic[:, 0]
        out["sic_vol_nh"] = sic[:, 1]
        out["sic_vol_sh"] = sic[:, 2]
        out["sic_area_nh"] = sic[:, 3]
        out["sic_area_sh"] = sic[:, 4]
        out["sic_hmax"] = sic[:, 5]
        out["sic_tmin"] = sic[:, 8]
        out["sic_albmax"] = sic[:, 11]
    return out
