"""
PC-003809: Orchestrator for the SEVN v2.17.5 population-synthesis suite.
Runs resumable, single-Z hardlinked SEVN runs (max 4 OpenMP threads) covering:
  - Group A: Metallicity curve Z = 1e-11 (Pop III) -> 0.02 (int1, kroupa, sal)
  - Group B: Pop III (Z=1e-11) IMF sweep (Sal, Int-2, Int-1, Int-0.5, Int-0, Top, LogFlat5)
  - Group C: BPS systematic sweep at Z=1e-11 and Z=5e-4 (0.025 Zsun)
  - Group D: MIST (<2 Msun donor) differential check (mtrack_min=0.98 vs 2.0)
  - Group E: Monte Carlo (n_bin) and accretion-disk radial-grid (n_r) convergence tables
Stores compact JSON summaries under .tmp/PC-003809/runs/ (or $OUT_DIR).
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if "PC003809_TMP" in os.environ:
    TMP = os.environ["PC003809_TMP"]
elif os.path.isdir(os.path.join(HERE, "..", ".tmp")):
    TMP = os.path.abspath(os.path.join(HERE, "..", ".tmp", "PC-003809"))
else:
    TMP = os.path.abspath(os.path.join(HERE, "..", "..", ".tmp", "PC-003809"))
DRIVER = os.path.join(TMP, "driver_build", "sevn_pop_driver")
TABLES_ROOT = os.path.join(TMP, "sevn", "tables")
ZDIRS_ROOT = os.path.join(TMP, "zdirs_auto")
OUT_DIR = os.environ.get("PC003809_RUNS", os.path.join(TMP, "runs"))

# Exact SEVN folder mapping for PARSEC and MIST
PARSEC_Z_MAP = {
    1e-11: "000000000001",
    1e-6:  "0000001",
    1e-4:  "00001",
    5e-4:  "00005",
    1e-3:  "0001",
    2e-3:  "0002",
    4e-3:  "0004",
    6e-3:  "0006",
    1.4e-2: "0014",
    2e-2:  "002",
}

MIST_Z_MAP = {
    1.42857e-6: "000000142857",
    4.51753e-4: "0000451753",
    1.42857e-2: "00142857",
}

PARSEC_ORDER = ["000000000001", "0000001", "00001", "00005", "0001", "0002", "0004", "0006", "0008", "001", "0014", "0017", "002", "003", "004"]
MIST_ORDER = ["000000142857", "000000451753", "00000142857", "00000451753", "0000142857", "0000254039", "0000451753", "0000803343", "000142857", "000254039", "000451753", "000803343", "00142857", "00254039", "00451753"]


def ensure_zdir(table_name: str, z_folder: str, order: list[str]) -> str:
    """Create a minimal 2-metallicity hardlink dir so SEVN loads fast (requires >=2 Z folders)."""
    dst = os.path.join(ZDIRS_ROOT, table_name, z_folder)
    if os.path.isdir(dst) and len(os.listdir(dst)) >= 2:
        return dst
    os.makedirs(dst, exist_ok=True)
    idx = order.index(z_folder)
    pair = [z_folder]
    neighbor = order[idx + 1] if idx + 1 < len(order) else order[idx - 1]
    pair.append(neighbor)
    for zf in pair:
        src = os.path.join(TABLES_ROOT, table_name, zf)
        target = os.path.join(dst, zf)
        if not os.path.exists(target):
            subprocess.check_call(["cp", "-al", src, target])
    return dst


def run_one(name: str, params: dict, n_threads: int = 4, force: bool = False) -> dict:
    os.makedirs(OUT_DIR, exist_ok=True)
    out_path = os.path.join(OUT_DIR, f"{name}.json")
    if os.path.exists(out_path) and not force:
        with open(out_path) as f:
            d = json.load(f)
        print(f"[SKIP] {name} (exists, wall={d['stats']['wall_s']:.2f}s)")
        return d

    table_name = params.get("table_name", "SEVNtracks_parsec_ov05_AGB")
    Z = params["Z"]
    if "MIST" in table_name:
        z_dir = ensure_zdir(table_name, MIST_Z_MAP[Z], MIST_ORDER)
    elif "popIII" in table_name:
        z_dir = os.path.join(TABLES_ROOT, table_name)
    else:
        z_dir = ensure_zdir(table_name, PARSEC_Z_MAP[Z], PARSEC_ORDER)

    he_dir = os.path.join(TABLES_ROOT, "SEVNtracks_parsec_pureHe36")
    cmd = [
        DRIVER,
        f"--tables={z_dir}",
        f"--tables_he={he_dir}",
        f"--Z={Z}",
        f"--imf={params['imf']}",
        f"--n_bin={params['n_bin']}",
        f"--n_sin={params.get('n_sin', max(2000, params['n_bin'] // 4))}",
        f"--n_threads={n_threads}",
        f"--seed={params.get('seed', 42)}",
        f"--out={out_path}",
    ]
    passthrough = [
        "alpha", "mmin", "mmax", "mtrack_min", "f_b", "pairing", "qmin_floor",
        "period_mode", "ecc_mode", "n_r", "t_end", "ce_alpha", "ce_lambda",
        "sn_kicks", "sn_kick_std", "sn_mode", "sn_pisn", "eddf", "rlo_f_mt",
        "rlo_stability", "rlo_mode", "walpha", "winds_mode", "l_min_erg",
        "f_sc", "gamma_c",
    ]
    if params.get("no_tabuse_extra", False):
        cmd.append("--no_tabuse_extra")
    if params.get("sn_only", False):
        cmd.append("--sn_only")
    for k in passthrough:
        if k in params:
            cmd.append(f"--{k}={params[k]}")

    t0 = time.time()
    print(f"[RUN ] {name} ...", flush=True)
    res = subprocess.run(cmd, capture_output=True, text=True)
    dt = time.time() - t0
    if res.returncode != 0:
        print(f"[FAIL] {name} rc={res.returncode} dt={dt:.1f}s\n{res.stderr[-500:]}\n{res.stdout[-500:]}")
        raise RuntimeError(f"Run {name} failed")
    last_line = [ln for ln in res.stdout.splitlines() if ln.startswith("[DONE]")]
    print(f"       {last_line[-1] if last_line else res.stdout.strip()} (proc {dt:.1f}s)", flush=True)
    # Remove tiny dummy list file created by driver
    dummy = out_path + ".dummy_list.txt"
    if os.path.exists(dummy):
        os.remove(dummy)
    with open(out_path) as f:
        return json.load(f)


def build_jobs(n_std: int = 8000, n_var: int = 4000, n_sal: int = 50000, n_kroupa: int = 60000,
               n_conv_hi: int = 25000, n_threads: int = 4) -> list[tuple[str, dict]]:
    jobs: list[tuple[str, dict]] = []

    # Group A: Metallicity sequence (Z = 1e-11 -> 0.02)
    z_seq = [1e-11, 1e-6, 1e-4, 5e-4, 1e-3, 2e-3, 6e-3, 1.4e-2, 2e-2]
    for Z in z_seq:
        ztag = "1.4em2" if Z == 1.4e-2 else f"{Z:.0e}".replace("+", "").replace("e-0", "em").replace("e-", "em")
        nb = n_std if Z in (1e-11, 1e-6, 5e-4, 2e-2) else n_var
        jobs.append((f"A_int1_Z{ztag}", {"Z": Z, "imf": "int1", "n_bin": nb, "n_sin": max(1500, nb // 4)}))
    for Z in [1e-11, 1e-6, 1e-4, 5e-4, 2e-3, 1.4e-2, 2e-2]:
        ztag = "1.4em2" if Z == 1.4e-2 else f"{Z:.0e}".replace("+", "").replace("e-0", "em").replace("e-", "em")
        jobs.append((f"A_kroupa_Z{ztag}", {"Z": Z, "imf": "kroupa", "n_bin": n_kroupa, "n_sin": n_kroupa // 10, "t_end": 1000.0}))
    for Z in [1e-11, 1e-6, 5e-4, 2e-2]:
        ztag = f"{Z:.0e}".replace("+", "").replace("e-0", "em").replace("e-", "em")
        jobs.append((f"A_sal_Z{ztag}", {"Z": Z, "imf": "sal", "n_bin": n_sal, "n_sin": n_sal // 10}))

    # Cross-check SEVN_parsec_ov05_AGB_popIII table identity at Z=1e-11
    jobs.append(("A_check_popIII_table", {
        "table_name": "SEVN_parsec_ov05_AGB_popIII", "Z": 1e-11, "imf": "int1",
        "n_bin": n_var, "n_sin": n_var // 4,
    }))

    # Group B: Pop III (Z=1e-11) IMF suite (matching Gessey-Jones+25 Table 1 + logflat5)
    for imf, nb in [("int2", n_std * 2), ("int05", n_std), ("int0", n_std),
                    ("top", n_std), ("logflat5", n_var)]:
        jobs.append((f"B_popIII_{imf}", {"Z": 1e-11, "imf": imf, "n_bin": nb, "n_sin": max(1500, nb // 4)}))

    # Group B2: EMP (Z=5e-4 = 0.025 Zsun) IMF suite for direct comparison
    for imf, nb in [("int2", n_std), ("int05", n_var), ("int0", n_var), ("top", n_var)]:
        jobs.append((f"B_emp_{imf}", {"Z": 5e-4, "imf": imf, "n_bin": nb, "n_sin": max(1500, nb // 4)}))

    # Group C: BPS systematic sweep at Z=1e-11 (int1)
    bps_vars = [
        ("pair_sana_qflat", {"pairing": "sana_qflat", "qmin_floor": 0.1}),
        ("pair_qflat_full", {"pairing": "sana_qflat", "qmin_floor": 0.0}),
        ("period_logflat",  {"period_mode": "logflat"}),
        ("ecc_zero",        {"ecc_mode": "zero"}),
        ("ecc_sana",        {"ecc_mode": "sana"}),
        ("ce_a0.3",         {"ce_alpha": 0.3}),
        ("ce_a1.0",         {"ce_alpha": 1.0}),
        ("ce_a5.0",         {"ce_alpha": 5.0}),
        ("kick_zeros",      {"sn_kicks": "zeros"}),
        ("kick_cc15",       {"sn_kicks": "cc15"}),
        ("kick_disberg",    {"sn_kicks": "disberg"}),
        ("kick_hobbs",      {"sn_kicks": "hobbs", "sn_kick_std": 265.0}),
        ("sn_rapid",        {"sn_mode": "rapid"}),
        ("pisn_farmer19",   {"sn_pisn": "farmer19"}),
        ("pisn_disabled",   {"sn_pisn": "disabled"}),
        ("mt_fmt0.2",       {"rlo_f_mt": 0.2}),
        ("mt_fmt1.0",       {"rlo_f_mt": 1.0}),
        ("mt_eddf1",        {"eddf": 1.0}),
        ("rlostab_hurley",  {"rlo_stability": "qcrit_hurley"}),
        ("rlostab_neijssel",{"rlo_stability": "qcrit_cosmic_neijssel"}),
        ("walpha_0.5",      {"walpha": 0.5}),
        ("fb_0.50",         {"f_b": 0.50}),
        ("tend_13800",      {"t_end": 13800.0, "n_bin": min(n_var, 3000)}),
        ("lmin_1e36",       {"l_min_erg": 1e36}),
    ]
    for tag, ov in bps_vars:
        p = {"Z": 1e-11, "imf": "int1", "n_bin": n_var, "n_sin": max(1000, n_var // 4)}
        p.update(ov)
        jobs.append((f"C_popIII_{tag}", p))

    # Top IMF PISN variation (where PISN channel actually operates!)
    for tag, ov in [("pisn_farmer19", {"sn_pisn": "farmer19"}), ("pisn_disabled", {"sn_pisn": "disabled"})]:
        p = {"Z": 1e-11, "imf": "top", "n_bin": n_var, "n_sin": max(1000, n_var // 4)}
        p.update(ov)
        jobs.append((f"C_top_{tag}", p))

    # Key EMP (Z=5e-4) pairing/kick/CE checks to test whether Z=0 vs 0.025 Zsun ratio flips!
    for tag, ov in [
        ("pair_sana_qflat", {"pairing": "sana_qflat", "qmin_floor": 0.1}),
        ("ce_a1.0",         {"ce_alpha": 1.0}),
        ("kick_zeros",      {"sn_kicks": "zeros"}),
        ("kick_hobbs",      {"sn_kicks": "hobbs", "sn_kick_std": 265.0}),
        ("mt_eddf1",        {"eddf": 1.0}),
    ]:
        p = {"Z": 5e-4, "imf": "int1", "n_bin": n_var, "n_sin": max(1000, n_var // 4)}
        p.update(ov)
        jobs.append((f"C_emp_{tag}", p))

    # sana_qflat across metallicity curve Z=1e-11..0.02
    for Z in [1e-11, 1e-6, 1e-4, 5e-4, 2e-3, 1.4e-2, 2e-2]:
        ztag = "1.4em2" if Z == 1.4e-2 else f"{Z:.0e}".replace("+", "").replace("e-0", "em").replace("e-", "em")
        jobs.append((f"C_qflat_int1_Z{ztag}", {
            "Z": Z, "imf": "int1", "pairing": "sana_qflat", "qmin_floor": 0.1,
            "n_bin": n_var, "n_sin": max(1000, n_var // 4),
        }))

    # Group D: MIST <2 Msun donor contribution check (same tracks: mtrack_min=0.98 vs 2.0, mmax=90)
    for Z in [1.42857e-6, 4.51753e-4, 1.42857e-2]:
        ztag = f"{Z:.2e}".replace("+", "").replace("e-0", "em").replace("e-", "em")
        for mmin_tr in [0.98, 2.0]:
            jobs.append((f"D_mist_sal_Z{ztag}_mt{mmin_tr}", {
                "table_name": "SEVNtracks_MIST_AGBrobust", "Z": Z,
                "imf": "custom", "alpha": 2.35, "mmin": 0.98, "mmax": 90.0,
                "mtrack_min": mmin_tr, "n_bin": n_sal, "n_sin": n_sal // 10,
                "t_end": 1000.0, "no_tabuse_extra": True,
            }))

    # Group E: Explicit convergence tables (n_bin and n_r, running ONE STEP BEYOND relied-upon setting!)
    for nb in [1000, 4000, 10000, n_conv_hi]:
        jobs.append((f"E_conv_popIII_n{nb}", {"Z": 1e-11, "imf": "int1", "n_bin": nb, "n_sin": max(1000, nb // 4)}))
    for nr in [16, 32, 64, 128]:
        jobs.append((f"E_conv_nr{nr}", {"Z": 1e-11, "imf": "int1", "n_bin": 4000, "n_sin": 1000, "n_r": nr}))

    # Group F: Supplemental well-sampled sana_qflat curves (Kroupa & Salpeter) + Salpeter Z=1e-4
    for Z in [1e-11, 1e-6, 1e-4, 5e-4, 2e-3, 1.4e-2, 2e-2]:
        ztag = "1.4em2" if Z == 1.4e-2 else f"{Z:.0e}".replace("+", "").replace("e-0", "em").replace("e-", "em")
        jobs.append((f"F_kroupa_qflat_Z{ztag}", {
            "Z": Z, "imf": "kroupa", "pairing": "sana_qflat", "qmin_floor": 0.1,
            "n_bin": n_kroupa, "n_sin": n_kroupa // 10, "t_end": 1000.0,
        }))
    jobs.append(("F_sal_Z1em4", {"Z": 1e-4, "imf": "sal", "n_bin": n_sal, "n_sin": n_sal // 10}))
    for Z in [1e-11, 5e-4, 2e-2]:
        ztag = f"{Z:.0e}".replace("+", "").replace("e-0", "em").replace("e-", "em")
        jobs.append((f"F_sal_qflat_Z{ztag}", {
            "Z": Z, "imf": "sal", "pairing": "sana_qflat", "qmin_floor": 0.1,
            "n_bin": 30000, "n_sin": 3000,
        }))

    # Group G: High-statistics --sn_only runs for converged single+binary PISN/CCSN yields
    jobs.extend([
        ("G_sn_popIII_sal", {"Z": 1e-11, "imf": "sal", "n_bin": 10000, "n_sin": 100000, "sn_only": True}),
        ("G_sn_popIII_int2", {"Z": 1e-11, "imf": "int2", "n_bin": 16000, "n_sin": 30000, "sn_only": True}),
        ("G_sn_popIII_int1", {"Z": 1e-11, "imf": "int1", "n_bin": 8000, "n_sin": 20000, "sn_only": True}),
        ("G_sn_popIII_int05", {"Z": 1e-11, "imf": "int05", "n_bin": 8000, "n_sin": 20000, "sn_only": True}),
        ("G_sn_popIII_int0", {"Z": 1e-11, "imf": "int0", "n_bin": 8000, "n_sin": 20000, "sn_only": True}),
        ("G_sn_popIII_top", {"Z": 1e-11, "imf": "top", "n_bin": 8000, "n_sin": 20000, "sn_only": True}),
        ("G_sn_popIII_logflat5", {"Z": 1e-11, "imf": "logflat5", "n_bin": 8000, "n_sin": 20000, "sn_only": True}),
        ("G_sn_emp_int1", {"Z": 5e-4, "imf": "int1", "n_bin": 8000, "n_sin": 20000, "sn_only": True}),
        ("G_sn_emp_top", {"Z": 5e-4, "imf": "top", "n_bin": 4000, "n_sin": 10000, "sn_only": True}),
    ])

    return jobs


def select_tier(jobs: list[tuple[str, dict]], mode: str) -> list[tuple[str, dict]]:
    job_map = dict(jobs)
    if mode == "sn_hi":
        return [(n, p) for n, p in jobs if n.startswith("G_sn_")]
    if mode == "tier1a":
        names = [
            "A_int1_Z1em11", "A_sal_Z1em11", "B_popIII_int2", "B_popIII_int05",
            "B_popIII_int0", "B_popIII_top", "B_popIII_logflat5",
        ]
        return [(n, job_map[n]) for n in names if n in job_map]
    if mode == "tier1b":
        names = [
            "A_int1_Z5em4", "A_sal_Z5em4", "B_emp_int2", "B_emp_int05", "B_emp_int0", "B_emp_top",
        ]
        return [(n, job_map[n]) for n in names if n in job_map]
    if mode == "tier1":
        names = [
            "A_int1_Z1em11", "A_sal_Z1em11", "B_popIII_int2", "B_popIII_int05",
            "B_popIII_int0", "B_popIII_top", "B_popIII_logflat5",
            "A_int1_Z5em4", "A_sal_Z5em4", "B_emp_int2", "B_emp_int05", "B_emp_int0", "B_emp_top",
        ]
        return [(n, job_map[n]) for n in names if n in job_map]
    if mode == "tier2_key":
        names = [
            "F_kroupa_qflat_Z1em11", "F_kroupa_qflat_Z1em6", "F_kroupa_qflat_Z1em4",
            "F_kroupa_qflat_Z5em4", "F_kroupa_qflat_Z2em3", "F_kroupa_qflat_Z1.4em2", "F_kroupa_qflat_Z2em2",
            "A_int1_Z1em4", "A_int1_Z1em6", "A_int1_Z2em2",
            "C_qflat_int1_Z1em11", "C_qflat_int1_Z1em4", "C_qflat_int1_Z5em4", "C_qflat_int1_Z2em2",
            "F_sal_Z1em4", "A_sal_Z1em6", "A_sal_Z2em2",
            "F_sal_qflat_Z1em11", "F_sal_qflat_Z5em4", "F_sal_qflat_Z2em2",
            "A_kroupa_Z1em11", "A_kroupa_Z1em6", "A_kroupa_Z1em4", "A_kroupa_Z5em4",
            "A_kroupa_Z2em3", "A_kroupa_Z1.4em2", "A_kroupa_Z2em2",
        ]
        return [(n, job_map[n]) for n in names if n in job_map]
    if mode == "tier2":
        names = [
            "A_int1_Z1em6", "A_int1_Z1em4", "A_int1_Z1em3", "A_int1_Z2em3",
            "A_int1_Z6em3", "A_int1_Z1.4em2", "A_int1_Z2em2",
            "C_qflat_int1_Z1em11", "C_qflat_int1_Z1em6", "C_qflat_int1_Z1em4",
            "C_qflat_int1_Z5em4", "C_qflat_int1_Z2em3", "C_qflat_int1_Z1.4em2", "C_qflat_int1_Z2em2",
            "F_kroupa_qflat_Z1em11", "F_kroupa_qflat_Z1em6", "F_kroupa_qflat_Z1em4",
            "F_kroupa_qflat_Z5em4", "F_kroupa_qflat_Z2em3", "F_kroupa_qflat_Z1.4em2", "F_kroupa_qflat_Z2em2",
            "A_sal_Z1em6", "F_sal_Z1em4", "A_sal_Z2em2",
            "F_sal_qflat_Z1em11", "F_sal_qflat_Z5em4", "F_sal_qflat_Z2em2",
        ]
        return [(n, job_map[n]) for n in names if n in job_map]
    if mode == "tier3_top":
        names = [
            "C_popIII_mt_eddf1", "C_popIII_pisn_disabled", "C_popIII_ce_a0.3",
            "C_popIII_fb_0.50", "C_popIII_mt_fmt0.2", "C_popIII_ce_a1.0",
            "C_popIII_pair_sana_qflat", "C_popIII_mt_fmt1.0", "C_popIII_rlostab_hurley",
            "C_popIII_ecc_zero", "C_popIII_ce_a5.0", "C_popIII_kick_hobbs",
            "C_popIII_kick_zeros", "C_top_pisn_disabled",
        ]
        return [(n, job_map[n]) for n in names if n in job_map]
    if mode == "tier3":
        return [(n, p) for n, p in jobs if n.startswith(("C_popIII_", "C_top_", "C_emp_"))]
    return jobs


def main() -> None:
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    n_threads = int(os.environ.get("PC003809_THREADS", "2"))
    if mode == "fast":
        jobs = build_jobs(n_std=4000, n_var=2500, n_sal=25000, n_kroupa=30000, n_conv_hi=10000, n_threads=n_threads)
    else:
        jobs = build_jobs(n_std=8000, n_var=4000, n_sal=50000, n_kroupa=60000, n_conv_hi=25000, n_threads=n_threads)
        jobs = select_tier(jobs, mode)
    t_start = time.time()
    print(f"[SUITE] mode={mode}, {len(jobs)} jobs, n_threads={n_threads}, out={OUT_DIR}", flush=True)
    for idx, (name, p) in enumerate(jobs):
        print(f"--- [{idx+1}/{len(jobs)}] ---", flush=True)
        run_one(name, p, n_threads=n_threads)
    print(f"[SUITE DONE] total elapsed {time.time()-t_start:.1f}s")


if __name__ == "__main__":
    main()
