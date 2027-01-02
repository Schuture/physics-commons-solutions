#!/usr/bin/env python3
"""
Reproduces all revision checks for PC-014724 (Review Points 1, 2, and 3):
  - Compiles hall_mhd.cpp and test_electrons.cpp using fft.hpp in this folder.
  - Point 1: Time-controlled entry-vs-escape current-density comparisons
    (|J|/J_rms(t), instantaneous |J(t_ev)|/J_rms(t_ev), time-stratified van Elteren,
    and paired Wilcoxon) across 2.5D and 3D baseline, seed, ideal-ablation,
    dB0=0.60, and late-window regimes.
  - Point 2: E_b(t) evolution, sub-window tests ([0, 2.15], [0, 3.0], [1.5, 4.5],
    [2.2, 5.2], [4.5, 7.5]), multi-seed late windows (seeds 42, 101, 202), and
    initial-Alfven-ratio and spectral-band growing-E_b vs decaying-E_b comparisons
    over [1.5, 4.5] at similar b_rms.
  - Updates data/ and figures/{fig5_entry_escape_causes,fig8_revision_checks}.png
    via make_report_assets.py.

Usage:
  OMP_NUM_THREADS=2 python3 run_revision_checks.py [all|d2|d3]
"""
import csv, os, subprocess, sys, time

ROOT = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get("PC014724_WORK", os.path.join(os.getcwd(), ".tmp", "work"))
os.makedirs(WORK, exist_ok=True)

ENV = os.environ.copy()
ENV["OMP_NUM_THREADS"] = ENV.get("OMP_NUM_THREADS", "2")
ENV["OPENBLAS_NUM_THREADS"] = "1"
ENV["MKL_NUM_THREADS"] = "1"

HALL = os.path.join(WORK, "hall_mhd")
ELEC = os.path.join(WORK, "test_electrons")


def run(cmd, tag=""):
    t0 = time.time()
    print(f"[RUN {tag}] {' '.join(cmd)}", flush=True)
    subprocess.run(cmd, env=ENV, check=True)
    print(f"[OK  {tag}] {time.time() - t0:.1f}s", flush=True)


def compile_codes():
    run(["g++", "-O3", "-march=native", "-std=c++17", "-fopenmp", "-Wall", "-Wextra",
         os.path.join(ROOT, "hall_mhd.cpp"), "-o", HALL], "compile hall_mhd")
    run(["g++", "-O3", "-march=native", "-std=c++17", "-fopenmp", "-Wall", "-Wextra",
         os.path.join(ROOT, "test_electrons.cpp"), "-o", ELEC], "compile test_electrons")


def ensure_mhd(name, args):
    out = os.path.join(WORK, "mhd", name)
    if os.path.exists(os.path.join(out, "meta.txt")) and os.path.exists(os.path.join(out, "frames.bin")):
        return out
    run([HALL] + args + ["--outdir", out], f"mhd:{name}")
    return out


def ensure_elec(name, args):
    out = os.path.join(WORK, "runs", name)
    if os.path.exists(os.path.join(out, "summary.json")) and os.path.exists(os.path.join(out, "events.csv")):
        return out
    run([ELEC] + args + ["--outdir", out], f"elec:{name}")
    return out


def mean_ell_J(mhd_dir, t0, t1):
    vals = []
    for row in csv.DictReader(open(os.path.join(mhd_dir, "diag.csv"))):
        t = float(row["t"])
        if t0 - 1e-9 <= t <= t1 + 1e-9:
            vals.append(float(row["ell_J"]))
    return sum(vals) / len(vals) if vals else 0.20


def main():
    stage = sys.argv[1] if len(sys.argv) > 1 else "all"
    compile_codes()

    if stage in ("all", "d2"):
        m_base = ensure_mhd("d2_n128_db030", [
            "--dim", "2", "--N", "128", "--di", "0.06", "--nu", "8e-4", "--eta", "8e-4",
            "--db", "0.30", "--kmin", "2", "--kmax", "4", "--dt", "0.004",
            "--t_end", "4.5", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", "42"])
        ell = mean_ell_J(m_base, 1.5, 4.5)
        for nm, extra in [
            ("d2_amp030_a400", ["--alpha", "400", "--save_ts"]),
            ("d2_abl_ideal",   ["--alpha", "400", "--no_hall", "--no_res", "--save_ts"]),
            ("d2_abl_nores",   ["--alpha", "400", "--no_res", "--save_ts"]),
            ("d2_abl_nohall",  ["--alpha", "400", "--no_hall"]),
            ("d2_amp030_a150", ["--alpha", "150"]),
            ("d2_amp030_a60",  ["--alpha", "60"]),
            ("d2_amp030_a25",  ["--alpha", "25"]),
        ]:
            ensure_elec(nm, ["--field_dir", m_base, "--method", "boris", "--n_part", "4096",
                             "--v0", "10", "--c", "100", "--d_theta", "0.1", "--t_max", "3.0",
                             "--ell", f"{ell:.6f}"] + extra)
        ensure_elec("d2_amp030_a1000", ["--field_dir", m_base, "--method", "boris", "--n_part", "2048",
                                        "--v0", "10", "--c", "100", "--alpha", "1000", "--d_theta", "0.1",
                                        "--t_max", "3.0", "--ell", f"{ell:.6f}"])

        m_full = ensure_mhd("d2_n128_db030_full", [
            "--dim", "2", "--N", "128", "--di", "0.06", "--nu", "8e-4", "--eta", "8e-4",
            "--db", "0.30", "--kmin", "2", "--kmax", "4", "--dt", "0.0025",
            "--t_end", "7.5", "--t_save_start", "0.0", "--t_save_dt", "0.05", "--seed", "42"])
        for nm, ts, tm, ell_w, extra in [
            ("d2_win_00_215",       "0.0", "2.15", "0.25", ["--save_ts"]),
            ("d2_win_00_215_nores", "0.0", "2.15", "0.25", ["--no_res", "--save_ts"]),
            ("d2_win_00_30",        "0.0", "3.0",  "0.25", ["--save_ts"]),
            ("d2_win_00_30_nores",  "0.0", "3.0",  "0.25", ["--no_res", "--save_ts"]),
            ("d2_win_22_52",        "2.2", "3.0",  "0.17", ["--save_ts"]),
            ("d2_win_22_52_nores",  "2.2", "3.0",  "0.17", ["--no_res", "--save_ts"]),
            ("d2_late_a400",        "4.5", "3.0",  "0.16", ["--save_ts"]),
            ("d2_late_nores",       "4.5", "3.0",  "0.16", ["--no_res", "--save_ts"]),
        ]:
            ensure_elec(nm, ["--field_dir", m_full, "--method", "boris", "--n_part", "4096",
                             "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                             "--t_start", ts, "--t_max", tm, "--ell", ell_w] + extra)

        for sd in (101, 202):
            ms = ensure_mhd(f"d2_n128_db030_s{sd}", [
                "--dim", "2", "--N", "128", "--di", "0.06", "--nu", "8e-4", "--eta", "8e-4",
                "--db", "0.30", "--kmin", "2", "--kmax", "4", "--dt", "0.004",
                "--t_end", "7.5", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", str(sd)])
            el1 = mean_ell_J(ms, 1.5, 4.5)
            el2 = mean_ell_J(ms, 4.5, 7.5)
            ensure_elec(f"d2_seed{sd}_a400", ["--field_dir", ms, "--method", "boris", "--n_part", "4096",
                                              "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                              "--t_start", "1.5", "--t_max", "3.0", "--ell", f"{el1:.6f}", "--save_ts"])
            ensure_elec(f"d2_win22_s{sd}_a400", ["--field_dir", ms, "--method", "boris", "--n_part", "4096",
                                                 "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                                 "--t_start", "2.2", "--t_max", "3.0", "--ell", f"{el1:.6f}", "--save_ts"])
            ensure_elec(f"d2_late_s{sd}_a400", ["--field_dir", ms, "--method", "boris", "--n_part", "4096",
                                                "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                                "--t_start", "4.5", "--t_max", "3.0", "--ell", f"{el2:.6f}", "--save_ts"])
            ensure_elec(f"d2_late_s{sd}_nores", ["--field_dir", ms, "--method", "boris", "--n_part", "4096",
                                                 "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                                 "--t_start", "4.5", "--t_max", "3.0", "--ell", f"{el2:.6f}", "--no_res", "--save_ts"])

        m60 = ensure_mhd("d2_n128_db060", [
            "--dim", "2", "--N", "128", "--di", "0.06", "--nu", "8e-4", "--eta", "8e-4",
            "--db", "0.60", "--kmin", "2", "--kmax", "4", "--dt", "0.002",
            "--t_end", "4.5", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", "42"])
        ell60 = mean_ell_J(m60, 1.5, 4.5)
        ensure_elec("d2_amp060_a400", ["--field_dir", m60, "--method", "boris", "--n_part", "4096",
                                       "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                       "--t_max", "3.0", "--ell", f"{ell60:.6f}"])
        ensure_elec("d2_amp060_a150", ["--field_dir", m60, "--method", "boris", "--n_part", "4096",
                                       "--v0", "10", "--c", "100", "--alpha", "150", "--d_theta", "0.1",
                                       "--t_max", "3.0", "--ell", f"{ell60:.6f}"])

        mg = ensure_mhd("d2_n128_grow_Eb", [
            "--dim", "2", "--N", "128", "--di", "0.06", "--nu", "8e-4", "--eta", "8e-4",
            "--db", "0.18", "--du", "0.60", "--kmin", "2", "--kmax", "4", "--dt", "0.003",
            "--t_end", "4.5", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", "42"])
        elg = mean_ell_J(mg, 1.5, 4.5)
        ensure_elec("d2_grow_Eb_a400", ["--field_dir", mg, "--method", "boris", "--n_part", "4096",
                                        "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                        "--t_max", "3.0", "--ell", f"{elg:.6f}", "--save_ts"])
        ensure_elec("d2_grow_Eb_nores", ["--field_dir", mg, "--method", "boris", "--n_part", "4096",
                                         "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                         "--t_max", "3.0", "--ell", f"{elg:.6f}", "--no_res", "--save_ts"])

        md = ensure_mhd("d2_n128_decay_Eb", [
            "--dim", "2", "--N", "128", "--di", "0.06", "--nu", "8e-4", "--eta", "8e-4",
            "--db", "0.38", "--du", "0.10", "--kmin", "2", "--kmax", "4", "--dt", "0.004",
            "--t_end", "4.5", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", "42"])
        eld = mean_ell_J(md, 1.5, 4.5)
        ensure_elec("d2_decay_Eb_a400", ["--field_dir", md, "--method", "boris", "--n_part", "4096",
                                         "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                         "--t_max", "3.0", "--ell", f"{eld:.6f}", "--save_ts"])
        ensure_elec("d2_decay_Eb_nores", ["--field_dir", md, "--method", "boris", "--n_part", "4096",
                                          "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                          "--t_max", "3.0", "--ell", f"{eld:.6f}", "--no_res", "--save_ts"])

        # b_rms- and J_rms-matched growing (k=[2,4]) vs decaying (k=[4,5]) E_b over [1.5, 4.5]
        mgj = ensure_mhd("d2_n128_grow_Jmatch", [
            "--dim", "2", "--N", "128", "--di", "0.06", "--nu", "8e-4", "--eta", "8e-4",
            "--db", "0.24", "--du", "0.42", "--kmin", "2", "--kmax", "4", "--dt", "0.004",
            "--t_end", "4.5", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", "42"])
        elgj = mean_ell_J(mgj, 1.5, 4.5)
        ensure_elec("d2_grow_Jmatch_a400", ["--field_dir", mgj, "--method", "boris", "--n_part", "4096",
                                            "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                            "--t_max", "3.0", "--ell", f"{elgj:.6f}", "--save_ts"])
        ensure_elec("d2_grow_Jmatch_nores", ["--field_dir", mgj, "--method", "boris", "--n_part", "4096",
                                             "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                             "--t_max", "3.0", "--ell", f"{elgj:.6f}", "--no_res", "--save_ts"])

        mdj = ensure_mhd("d2_n128_decay_Jmatch", [
            "--dim", "2", "--N", "128", "--di", "0.06", "--nu", "8e-4", "--eta", "8e-4",
            "--db", "0.37", "--du", "0.12", "--kmin", "4", "--kmax", "5", "--dt", "0.004",
            "--t_end", "4.5", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", "42"])
        eldj = mean_ell_J(mdj, 1.5, 4.5)
        ensure_elec("d2_decay_Jmatch_a400", ["--field_dir", mdj, "--method", "boris", "--n_part", "4096",
                                             "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                             "--t_max", "3.0", "--ell", f"{eldj:.6f}", "--save_ts"])
        ensure_elec("d2_decay_Jmatch_nores", ["--field_dir", mdj, "--method", "boris", "--n_part", "4096",
                                              "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                              "--t_max", "3.0", "--ell", f"{eldj:.6f}", "--no_res", "--save_ts"])

    if stage in ("all", "d3"):
        m3 = ensure_mhd("d3_n64_db030", [
            "--dim", "3", "--N", "64", "--di", "0.10", "--nu", "2e-3", "--eta", "2e-3",
            "--db", "0.30", "--kmin", "2", "--kmax", "4", "--dt", "0.012",
            "--t_end", "4.0", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", "42"])
        el3 = mean_ell_J(m3, 1.5, 3.96)
        for nm, extra in [
            ("d3_amp030_a400", ["--alpha", "400", "--save_ts"]),
            ("d3_abl_ideal",   ["--alpha", "400", "--no_hall", "--no_res", "--save_ts"]),
            ("d3_abl_nores",   ["--alpha", "400", "--no_res", "--save_ts"]),
            ("d3_amp030_a150", ["--alpha", "150"]),
            ("d3_amp030_a60",  ["--alpha", "60"]),
            ("d3_amp030_a25",  ["--alpha", "25"]),
        ]:
            ensure_elec(nm, ["--field_dir", m3, "--method", "boris", "--n_part", "2048",
                             "--v0", "10", "--c", "100", "--d_theta", "0.1", "--t_max", "2.5",
                             "--ell", f"{el3:.6f}"] + extra)

        m3_60 = ensure_mhd("d3_n64_db060", [
            "--dim", "3", "--N", "64", "--di", "0.10", "--nu", "2e-3", "--eta", "2e-3",
            "--db", "0.60", "--kmin", "2", "--kmax", "4", "--dt", "0.010",
            "--t_end", "4.0", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", "42"])
        ensure_elec("d3_amp060_a400", ["--field_dir", m3_60, "--method", "boris", "--n_part", "2048",
                                       "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                       "--t_max", "2.5", "--ell", f"{mean_ell_J(m3_60, 1.5, 4.0):.6f}", "--save_ts"])

        for sd, dtm in ((101, "0.012"), (202, "0.010")):
            ms3 = ensure_mhd(f"d3_n64_db030_s{sd}", [
                "--dim", "3", "--N", "64", "--di", "0.10", "--nu", "2e-3", "--eta", "2e-3",
                "--db", "0.30", "--kmin", "2", "--kmax", "4", "--dt", dtm,
                "--t_end", "4.0", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", str(sd)])
            ensure_elec(f"d3_seed{sd}_a400", ["--field_dir", ms3, "--method", "boris", "--n_part", "2048",
                                              "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                              "--t_max", "2.5", "--ell", f"{mean_ell_J(ms3, 1.5, 4.0):.6f}", "--save_ts"])

    env_assets = ENV.copy()
    env_assets["PC014724_WORK"] = WORK
    subprocess.run([sys.executable, os.path.join(ROOT, "make_report_assets.py")], env=env_assets, check=True)


if __name__ == "__main__":
    main()
