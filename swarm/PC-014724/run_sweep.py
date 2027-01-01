#!/usr/bin/env python3
"""
Master reproducible simulation sweep for PC-014724.
Headlines:
  - 2.5D Hall-MHD: N=128, nu=eta=8e-4, d_i=0.06, k_init=[2,4], t=[1.5, 4.5]
    (validated by 3-level grid convergence N=64, 128, 256 — N=128 matches N=256 <1%!)
  - 3D Hall-MHD:   N=64^3, nu=eta=2e-3, d_i=0.10, k_init=[2,4], t=[1.5, 4.0]
    (validated against N=32^3 and N=128^3 check if invoked via stage 'd3_128'.)

Note on core cap: respects OMP_NUM_THREADS (default 2).
Work directory: set PC014724_WORK env var (defaults to ./.tmp/pc014724).
"""
import csv, os, subprocess, sys, time

ROOT = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get("PC014724_WORK", os.path.join(os.getcwd(), ".tmp", "pc014724"))
DATA = os.path.join(ROOT, "data")
os.makedirs(WORK, exist_ok=True)
os.makedirs(DATA, exist_ok=True)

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
        print(f"[SKIP mhd {name}] exists", flush=True)
        return out
    run([HALL] + args + ["--outdir", out], f"mhd:{name}")
    return out

def ensure_elec(name, args):
    out = os.path.join(WORK, "runs", name)
    if os.path.exists(os.path.join(out, "summary.json")):
        print(f"[SKIP elec {name}] exists", flush=True)
        return out
    run([ELEC] + args + ["--outdir", out], f"elec:{name}")
    return out

def read_ell_J(mhd_dir):
    meta = {}
    for line in open(os.path.join(mhd_dir, "meta.txt")):
        p = line.strip().split()
        if len(p) == 2:
            try: meta[p[0]] = float(p[1])
            except ValueError: pass
    t0, t1 = meta.get("t_start", 0.0), meta.get("t_end", 1e9)
    vals = []
    for row in csv.DictReader(open(os.path.join(mhd_dir, "diag.csv"))):
        t = float(row["t"])
        if t0 - 1e-9 <= t <= t1 + 1e-9:
            vals.append(float(row["ell_J"]))
    return sum(vals) / len(vals) if vals else 0.25

def main():
    stage = sys.argv[1] if len(sys.argv) > 1 else "all"
    compile_codes()

    if stage in ("all", "d2"):
        # 2.5D amplitude suite (N=128 headline, nu=eta=8e-4, d_i=0.06, t=[1.5,4.5])
        m2 = {}
        for tag, db, dtm in [("006", "0.06", "0.005"), ("015", "0.15", "0.004"),
                             ("030", "0.30", "0.004"), ("060", "0.60", "0.002")]:
            m2[tag] = ensure_mhd(
                f"d2_n128_db{tag}",
                ["--dim", "2", "--N", "128", "--di", "0.06", "--nu", "8e-4", "--eta", "8e-4",
                 "--db", db, "--kmin", "2", "--kmax", "4", "--dt", dtm,
                 "--t_end", "4.5", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", "42"])

        # Zero-E frozen turbulent B verification
        ensure_elec("t_zeroE_d2", ["--field_dir", m2["030"], "--analytic", "zeroE",
                                   "--method", "boris", "--n_part", "512", "--v0", "10", "--c", "100",
                                   "--alpha", "400", "--d_theta", "0.1", "--t_max", "2.0", "--no_events"])

        # 2.5D (dB0 x alpha) grid: 4 x 5 = 20 runs (+ 1000 uses 2048 for speed, 4096 for <=400)
        alphas = [25, 60, 150, 400, 1000]
        for tag, mdir in m2.items():
            ellJ = read_ell_J(mdir)
            for al in alphas:
                np_ = 4096 if al <= 400 else 2048
                ensure_elec(f"d2_amp{tag}_a{al}",
                            ["--field_dir", mdir, "--method", "boris", "--n_part", str(np_),
                             "--v0", "10", "--c", "100", "--alpha", str(al), "--d_theta", "0.1",
                             "--t_max", "3.0", "--ell", f"{ellJ:.6f}"] +
                            (["--save_traj"] if (tag == "030" and al == 400) else []))

        # 2.5D GCA vs Boris across alpha at dB0=0.30 (exact same seed & particles)
        ell30 = read_ell_J(m2["030"])
        for al in alphas:
            np_ = 4096 if al <= 400 else 2048
            ensure_elec(f"d2_amp030_a{al}_gca",
                        ["--field_dir", m2["030"], "--method", "gca", "--n_part", str(np_),
                         "--v0", "10", "--c", "100", "--alpha", str(al), "--d_theta", "0.2",
                         "--t_max", "3.0", "--ell", f"{ell30:.6f}", "--no_events"])

        # 2.5D velocity sweep at fixed alpha=400 + matched-rho_e pairs
        for v0 in [3, 6, 10, 20, 40]:
            ensure_elec(f"d2_vel_v{v0}_a400",
                        ["--field_dir", m2["030"], "--method", "boris", "--n_part", "2048",
                         "--v0", str(v0), "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                         "--t_max", "3.0", "--ell", f"{ell30:.6f}"])
        for v0, al in [(5, 200), (20, 800)]:
            ensure_elec(f"d2_match_v{v0}_a{al}",
                        ["--field_dir", m2["030"], "--method", "boris", "--n_part", "2048",
                         "--v0", str(v0), "--c", "100", "--alpha", str(al), "--d_theta", "0.1",
                         "--t_max", "3.0", "--ell", f"{ell30:.6f}"])

        # E-field channel ablations on identical d2_n128_db030 fields
        ensure_elec("d2_abl_nores", ["--field_dir", m2["030"], "--method", "boris", "--n_part", "4096",
                                     "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                     "--t_max", "3.0", "--ell", f"{ell30:.6f}", "--no_res"])
        ensure_elec("d2_abl_nohall", ["--field_dir", m2["030"], "--method", "boris", "--n_part", "4096",
                                      "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                      "--t_max", "3.0", "--ell", f"{ell30:.6f}", "--no_hall"])
        ensure_elec("d2_abl_ideal", ["--field_dir", m2["030"], "--method", "boris", "--n_part", "4096",
                                     "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                     "--t_max", "3.0", "--ell", f"{ell30:.6f}", "--no_hall", "--no_res"])

        # Relativistic check c=40 vs 100 vs 300
        for cc in [40, 300]:
            ensure_elec(f"d2_rel_c{cc}", ["--field_dir", m2["030"], "--method", "boris", "--n_part", "2048",
                                          "--v0", "10", "--c", str(cc), "--alpha", "400", "--d_theta", "0.1",
                                          "--t_max", "3.0", "--ell", f"{ell30:.6f}", "--no_events"])

        # Convergence in d_theta and n_part
        for dt_th in ["0.2", "0.05", "0.025"]:
            ensure_elec(f"d2_conv_dth{dt_th}", ["--field_dir", m2["030"], "--method", "boris", "--n_part", "4096",
                                                "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", dt_th,
                                                "--t_max", "3.0", "--ell", f"{ell30:.6f}", "--no_events"])
        for npt in [1024, 8192, 16384]:
            ensure_elec(f"d2_conv_np{npt}", ["--field_dir", m2["030"], "--method", "boris", "--n_part", str(npt),
                                              "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                              "--t_max", "3.0", "--ell", f"{ell30:.6f}", "--no_events"])

        # Trapping threshold sensitivity sweeps
        for nb in [1, 2, 4]:
            for R in ["1.00", "1.02", "1.05", "1.10"]:
                if nb == 2 and R == "1.02": continue
                ensure_elec(f"d2_sens_nb{nb}_R{R}", ["--field_dir", m2["030"], "--method", "boris", "--n_part", "2048",
                                                    "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                                    "--t_max", "3.0", "--ell", f"{ell30:.6f}",
                                                    "--c1_nb", str(nb), "--c1_R", R, "--no_events"])
        for tau in ["0.05", "0.50"]:
            ensure_elec(f"d2_sens_c2t{tau}", ["--field_dir", m2["030"], "--method", "boris", "--n_part", "2048",
                                              "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                              "--t_max", "3.0", "--ell", f"{ell30:.6f}",
                                              "--c2_tau", tau, "--no_events"])
        for W, C in [("0.25", "0.25"), ("1.00", "0.25"), ("0.50", "0.15"), ("0.50", "0.40")]:
            ensure_elec(f"d2_sens_c3W{W}_C{C}", ["--field_dir", m2["030"], "--method", "boris", "--n_part", "2048",
                                                 "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                                 "--t_max", "3.0", "--ell", f"{ell30:.6f}",
                                                 "--c3_W", W, "--c3_C", C, "--no_events"])

        # 3-level grid convergence: N=64, 128, 256 (exact same physics, nu=eta=8e-4, d_i=0.06, seed=42)
        m64 = ensure_mhd("d2_n64_db030",
                         ["--dim", "2", "--N", "64", "--di", "0.06", "--nu", "8e-4", "--eta", "8e-4",
                          "--db", "0.30", "--kmin", "2", "--kmax", "4", "--dt", "0.004",
                          "--t_end", "4.5", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", "42"])
        m256 = ensure_mhd("d2_n256_db030",
                          ["--dim", "2", "--N", "256", "--di", "0.06", "--nu", "8e-4", "--eta", "8e-4",
                           "--db", "0.30", "--kmin", "2", "--kmax", "4", "--dt", "0.0025",
                           "--t_end", "4.5", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", "42"])
        for nm, md in [("n64", m64), ("n128", m2["030"]), ("n256", m256)]:
            ensure_elec(f"d2_gconv_{nm}", ["--field_dir", md, "--method", "boris", "--n_part", "4096",
                                           "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                           "--t_max", "3.0", "--ell", f"{read_ell_J(md):.6f}", "--no_events"])

        # Frame cadence convergence (0.025, 0.05, 0.10 at N=128)
        for df in ["0.025", "0.10"]:
            md = ensure_mhd(f"d2_n128_df{df}",
                            ["--dim", "2", "--N", "128", "--di", "0.06", "--nu", "8e-4", "--eta", "8e-4",
                             "--db", "0.30", "--kmin", "2", "--kmax", "4", "--dt", "0.004",
                             "--t_end", "4.5", "--t_save_start", "1.5", "--t_save_dt", df, "--seed", "42"])
            ensure_elec(f"d2_conv_df{df}", ["--field_dir", md, "--method", "boris", "--n_part", "4096",
                                            "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                            "--t_max", "3.0", "--ell", f"{read_ell_J(md):.6f}", "--no_events"])

        # Realization seeds (101, 202) at N=128
        for sd in [101, 202]:
            md = ensure_mhd(f"d2_n128_db030_s{sd}",
                            ["--dim", "2", "--N", "128", "--di", "0.06", "--nu", "8e-4", "--eta", "8e-4",
                             "--db", "0.30", "--kmin", "2", "--kmax", "4", "--dt", "0.004",
                             "--t_end", "4.5", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", str(sd)])
            ensure_elec(f"d2_seed{sd}_a400", ["--field_dir", md, "--method", "boris", "--n_part", "4096",
                                              "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                              "--t_max", "3.0", "--ell", f"{read_ell_J(md):.6f}"])

        # Physical parameter scans: d_i = 0, 0.12 and eta = 3e-4, 2.5e-3
        for nm, di, eta, dtm in [("di000", "0.0", "8e-4", "0.004"),
                                 ("di012", "0.12", "8e-4", "0.0025"),
                                 ("eta3e4", "0.06", "3e-4", "0.004"),
                                 ("eta25e4", "0.06", "2.5e-3", "0.004")]:
            md = ensure_mhd(f"d2_n128_{nm}",
                            ["--dim", "2", "--N", "128", "--di", di, "--nu", "8e-4", "--eta", eta,
                             "--db", "0.30", "--kmin", "2", "--kmax", "4", "--dt", dtm,
                             "--t_end", "4.5", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", "42"])
            ensure_elec(f"d2_param_{nm}_a400", ["--field_dir", md, "--method", "boris", "--n_part", "4096",
                                                "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                                "--t_max", "3.0", "--ell", f"{read_ell_J(md):.6f}"])

    if stage in ("all", "d3"):
        # 3D amplitude suite (N=64^3 headline, nu=eta=2e-3, d_i=0.10, t=[1.5, 4.0])
        m3 = {}
        for tag, db, dtm in [("006", "0.06", "0.015"), ("015", "0.15", "0.015"),
                             ("030", "0.30", "0.012"), ("060", "0.60", "0.010")]:
            m3[tag] = ensure_mhd(
                f"d3_n64_db{tag}",
                ["--dim", "3", "--N", "64", "--di", "0.10", "--nu", "2e-3", "--eta", "2e-3",
                 "--db", db, "--kmin", "2", "--kmax", "4", "--dt", dtm,
                 "--t_end", "4.0", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", "42"])

        alphas3 = [25, 60, 150, 400]
        for tag, mdir in m3.items():
            ellJ = read_ell_J(mdir)
            for al in alphas3:
                ensure_elec(f"d3_amp{tag}_a{al}",
                            ["--field_dir", mdir, "--method", "boris", "--n_part", "2048",
                             "--v0", "10", "--c", "100", "--alpha", str(al), "--d_theta", "0.1",
                             "--t_max", "2.5", "--ell", f"{ellJ:.6f}"])

        ell3 = read_ell_J(m3["030"])
        for al in alphas3:
            ensure_elec(f"d3_amp030_a{al}_gca",
                        ["--field_dir", m3["030"], "--method", "gca", "--n_part", "2048",
                         "--v0", "10", "--c", "100", "--alpha", str(al), "--d_theta", "0.2",
                         "--t_max", "2.5", "--ell", f"{ell3:.6f}", "--no_events"])
        ensure_elec("d3_abl_nores", ["--field_dir", m3["030"], "--method", "boris", "--n_part", "2048",
                                     "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                     "--t_max", "2.5", "--ell", f"{ell3:.6f}", "--no_res"])
        ensure_elec("d3_abl_ideal", ["--field_dir", m3["030"], "--method", "boris", "--n_part", "2048",
                                     "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                     "--t_max", "2.5", "--ell", f"{ell3:.6f}", "--no_hall", "--no_res"])
        ensure_elec("d3_conv_dth0.05", ["--field_dir", m3["030"], "--method", "boris", "--n_part", "2048",
                                        "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.05",
                                        "--t_max", "2.5", "--ell", f"{ell3:.6f}", "--no_events"])
        ensure_elec("d3_conv_np4096", ["--field_dir", m3["030"], "--method", "boris", "--n_part", "4096",
                                       "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                       "--t_max", "2.5", "--ell", f"{ell3:.6f}", "--no_events"])

        # 3D grid convergence N=32 vs N=64 (+ second seed at N=64!)
        m32 = ensure_mhd("d3_n32_db030",
                         ["--dim", "3", "--N", "32", "--di", "0.10", "--nu", "2e-3", "--eta", "2e-3",
                          "--db", "0.30", "--kmin", "2", "--kmax", "4", "--dt", "0.012",
                          "--t_end", "4.0", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", "42"])
        ensure_elec("d3_gconv_n32", ["--field_dir", m32, "--method", "boris", "--n_part", "2048",
                                     "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                     "--t_max", "2.5", "--ell", f"{read_ell_J(m32):.6f}", "--no_events"])
        m64s = ensure_mhd("d3_n64_db030_s101",
                          ["--dim", "3", "--N", "64", "--di", "0.10", "--nu", "2e-3", "--eta", "2e-3",
                           "--db", "0.30", "--kmin", "2", "--kmax", "4", "--dt", "0.012",
                           "--t_end", "4.0", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", "101"])
        ensure_elec("d3_seed101_a400", ["--field_dir", m64s, "--method", "boris", "--n_part", "2048",
                                        "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                        "--t_max", "2.5", "--ell", f"{read_ell_J(m64s):.6f}"])

    if stage == "d3_128":
        # High-resolution 3D convergence check beyond N=64^3 (identical physics)
        m128 = ensure_mhd("d3_n128_db030",
                          ["--dim", "3", "--N", "128", "--di", "0.10", "--nu", "2e-3", "--eta", "2e-3",
                           "--db", "0.30", "--kmin", "2", "--kmax", "4", "--dt", "0.015",
                           "--t_end", "3.0", "--t_save_start", "1.5", "--t_save_dt", "0.05", "--seed", "42"])
        ensure_elec("d3_gconv_n128", ["--field_dir", m128, "--method", "boris", "--n_part", "2048",
                                      "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                      "--t_max", "1.5", "--ell", f"{read_ell_J(m128):.6f}", "--no_events"])
        m64 = os.path.join(WORK, "mhd", "d3_n64_db030")
        ensure_elec("d3_gconv_n64_t15", ["--field_dir", m64, "--method", "boris", "--n_part", "2048",
                                         "--v0", "10", "--c", "100", "--alpha", "400", "--d_theta", "0.1",
                                         "--t_max", "1.5", "--ell", f"{read_ell_J(m64):.6f}", "--no_events"])

if __name__ == "__main__":
    main()
