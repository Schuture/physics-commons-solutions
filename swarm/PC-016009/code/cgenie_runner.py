"""Clean, self-contained cGENIE (worbe2, 36x36x8) runner & parser for PC-016009 / PC-016008."""
import os, re, shutil, subprocess, time
import numpy as np

BASE_RUN = os.path.abspath(".tmp/cgenie/output/probe_100y")
SOLCONST_0 = 1368.0
DELF2X = 5.77          # W/m2 per ln(CO2/278) from surflux.F:816
CO2_0 = 278.0          # ppm
STEPS_PER_YR = 96      # go_nyear=96
KOCN_LOOP = 5          # koverall_total = years * 96 * 5 = years * 480


def replace_nml(text, key, val):
    """Replace ` key=...,` inside a Fortran namelist safely."""
    pat = rf'(\b{re.escape(key)}\s*=\s*)([^,\n]+)'
    new, n = re.subn(pat, rf'\g<1>{val}', text)
    if n == 0:
        raise KeyError(f"Key {key} not found in namelist")
    return new


def write_forcings_dat(path, rows):
    """Write year-by-year forcings.dat: rows = list of (yr, co2_ppm, vol, aero, solar_Wm2)."""
    with open(path, 'w') as f:
        f.write("yr  co2_ppm  vol  aero  solar\n")
        for r in rows:
            f.write(f"{int(r[0]):6d} {float(r[1]):10.4f} {float(r[2]):10.4f} {float(r[3]):10.4f} {float(r[4]):12.6f}\n")


def setup_run(run_dir, years, restart_dir=None, restart_ext="1",
              co2_ppm=278.0, scl_fwf=1.0, hosing_sv=0.0, hosing_trend=0.0, nyears_hosing=0,
              forcings_rows=None, itstp_yr=5, iwstp_yr=None, nyear=96, kocn_loop=5,
              saln0=34.9, rel=0.9, extra_gold=None, extra_embm=None, keep_old=False):
    """Prepare a standalone cGENIE run directory under run_dir."""
    if os.path.exists(run_dir) and not keep_old:
        shutil.rmtree(run_dir)
    os.makedirs(run_dir, exist_ok=True)
    # Copy template namelists & binary
    for item in ["genie.exe", "data_genie", "data_GOLD", "data_EMBM", "data_goldSIC", "data_GEM"]:
        shutil.copy2(os.path.join(BASE_RUN, item), os.path.join(run_dir, item))
    for sub in ["goldstein", "embm", "goldsteinseaice", "archive", "main",
                "atchem", "biogem", "ecogem", "ents", "gemlite", "goldlite",
                "ocnlite", "plasim", "rokgem", "sedgem"]:
        os.makedirs(os.path.join(run_dir, sub), exist_ok=True)

    if iwstp_yr is None:
        iwstp_yr = years
    # Note: genie.exe runs koverall_total = years * nyear * kocn_loop
    koverall = int(round(years * nyear * kocn_loop))
    itstp = max(1, int(round(itstp_yr * nyear)))
    iwstp = max(1, int(round(iwstp_yr * nyear)))
    npstp = max(1, int(round(years * nyear * 2)))
    ianav = npstp

    # data_genie
    sg = open(os.path.join(run_dir, "data_genie")).read()
    sg = replace_nml(sg, "koverall_total", str(koverall))
    sg = replace_nml(sg, "kocn_loop", str(kocn_loop))
    sg = replace_nml(sg, "ksic_loop", str(kocn_loop))
    open(os.path.join(run_dir, "data_genie"), 'w').write(sg)

    # Restart handling
    ans = "n"
    rst_sub = None
    if restart_dir is not None:
        ans = "y"
        rst_sub = os.path.join(run_dir, "restart_in")
        os.makedirs(rst_sub, exist_ok=True)
        shutil.copy2(os.path.join(restart_dir, "goldstein", f"rst.{restart_ext}"),
                     os.path.join(rst_sub, "gold.rst"))
        shutil.copy2(os.path.join(restart_dir, "embm", f"rst.{restart_ext}"),
                     os.path.join(rst_sub, "embm.rst"))
        shutil.copy2(os.path.join(restart_dir, "goldsteinseaice", f"rst.{restart_ext}"),
                     os.path.join(rst_sub, "gsic.rst"))
    forc_dir = os.path.join(run_dir, "forc_in")
    os.makedirs(forc_dir, exist_ok=True)

    # data_GOLD
    s = open(os.path.join(run_dir, "data_GOLD")).read()
    s = replace_nml(s, "npstp", str(npstp))
    s = replace_nml(s, "iwstp", str(iwstp))
    s = replace_nml(s, "itstp", str(itstp))
    s = replace_nml(s, "ianav", str(ianav))
    s = replace_nml(s, "nyear", str(nyear))
    s = replace_nml(s, "ans", f'"{ans}"')
    s = replace_nml(s, "netout", '"n"')
    s = replace_nml(s, "debug_loop", ".true.")
    s = replace_nml(s, "hosing", f"{hosing_sv:.6f}")
    s = replace_nml(s, "hosing_trend", f"{hosing_trend:.8f}")
    s = replace_nml(s, "nyears_hosing", str(int(nyears_hosing)))
    if ans == "y":
        s = replace_nml(s, "rstdir_name", '"./restart_in"')
        s = replace_nml(s, "lin", '"gold.rst"')
    if extra_gold:
        for k, v in extra_gold.items():
            s = replace_nml(s, k, str(v))
    open(os.path.join(run_dir, "data_GOLD"), 'w').write(s)

    # data_EMBM
    s = open(os.path.join(run_dir, "data_EMBM")).read()
    s = replace_nml(s, "npstp", str(npstp))
    s = replace_nml(s, "iwstp", str(iwstp))
    s = replace_nml(s, "itstp", str(itstp))
    s = replace_nml(s, "ianav", str(ianav))
    s = replace_nml(s, "nyear", str(nyear))
    s = replace_nml(s, "ans", f'"{ans}"')
    s = replace_nml(s, "debug_loop", ".true.")
    s = replace_nml(s, "scl_fwf", f"{scl_fwf:.6f}")
    s = replace_nml(s, "atchem_radfor", '"n"')
    s = replace_nml(s, "radfor_scl_co2", f"{co2_ppm / CO2_0:.8f}")
    if forcings_rows is not None:
        write_forcings_dat(os.path.join(forc_dir, "forcings.dat"), forcings_rows)
        if ans == "y":
            shutil.copy2(os.path.join(forc_dir, "forcings.dat"),
                         os.path.join(rst_sub, "forcings.dat"))
            s = replace_nml(s, "rstdir_name", '"./restart_in"')
        else:
            s = replace_nml(s, "rstdir_name", '"./forc_in"')
        s = replace_nml(s, "useforc", ".true.")
        s = replace_nml(s, "forcname", '"forcings.dat"')
    else:
        s = replace_nml(s, "useforc", ".false.")
        if ans == "y":
            s = replace_nml(s, "rstdir_name", '"./restart_in"')
    if ans == "y":
        s = replace_nml(s, "lin", '"embm.rst"')
    if extra_embm:
        for k, v in extra_embm.items():
            s = replace_nml(s, k, str(v))
    open(os.path.join(run_dir, "data_EMBM"), 'w').write(s)

    # data_goldSIC
    s = open(os.path.join(run_dir, "data_goldSIC")).read()
    s = replace_nml(s, "npstp", str(npstp))
    s = replace_nml(s, "iwstp", str(iwstp))
    s = replace_nml(s, "itstp", str(itstp))
    s = replace_nml(s, "ianav", str(ianav))
    s = replace_nml(s, "nyear", str(nyear))
    s = replace_nml(s, "ans", f'"{ans}"')
    s = replace_nml(s, "debug_loop", ".true.")
    if ans == "y":
        s = replace_nml(s, "rstdir_name", '"./restart_in"')
        s = replace_nml(s, "lin", '"gsic.rst"')
    open(os.path.join(run_dir, "data_goldSIC"), 'w').write(s)
    return run_dir


def run_case(run_dir):
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    t0 = time.time()
    with open(os.path.join(run_dir, "run.log"), "w") as log:
        p = subprocess.run(["./genie.exe"], cwd=run_dir, env=env,
                           stdout=log, stderr=subprocess.STDOUT)
    dt = time.time() - t0
    if p.returncode != 0:
        raise RuntimeError(f"cGENIE failed in {run_dir} rc={p.returncode}")
    return dt


def load_opsit(run_dir):
    """Columns: yr, pac_min, pac_max, atl_min, atl_max, j_max, k_max."""
    p = os.path.join(run_dir, "goldstein", "rst.opsit")
    arr = np.loadtxt(p)
    if arr.ndim == 1:
        arr = arr[None, :]
    return arr


def load_airt(run_dir):
    """Columns: yr, nh_t, sh_t, max_t, i, j, min_t, i, j."""
    p = os.path.join(run_dir, "embm", "rst.airt")
    rows = []
    for line in open(p):
        s = line.strip()
        if not s or s.startswith('%'):
            continue
        rows.append([float(x) for x in s.split()])
    arr = np.array(rows)
    return arr


def load_sic(run_dir):
    """Columns: yr, nh_vol, sh_vol, nh_area, sh_area, max_h, i, j, min_t, i, j, max_alb, i, j."""
    p = os.path.join(run_dir, "goldsteinseaice", "rst.sic")
    rows = []
    for line in open(p):
        s = line.strip()
        if not s or s.startswith('%'):
            continue
        rows.append([float(x) for x in s.split()])
    return np.array(rows)


def load_flux(run_dir):
    """Row 0 = areas; rows 1+ = yr, fw_flx(1..5) [Sv], fx_flx(1..5) [PW]."""
    p = os.path.join(run_dir, "goldstein", "rst.flux")
    arr = np.loadtxt(p)
    return arr[0], arr[1:]
