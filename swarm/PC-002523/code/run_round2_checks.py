#!/usr/bin/env python3
"""
Standalone Round-2 revision driver (2 CPU cores):
Reproduces all Round-2 full-curve and extended verification datasets in submission/data/:
  1. epm_multiarrest.csv  : Sequential multi-nucleus arrest (K=0,1,2,4,8 vs matched-area random patches)
                            at L=256, w0=0.05, gdot=1e-3, n=8 seeds.
  2. epm_window_diag.csv  : Cumulative (yielded_ever) vs active 1-tau_0 window cluster diagnostics
                            across 9 (L, w0, gdot) regimes (86 runs).
  3. md_hom_paired_ext.csv: Multi-window (+0.02, +0.03, +0.05, peak-to-min) paired hom=0/1 MD audit
                            at N=4096 across n=8 T_init=0.04 seeds (gdot=1e-3, 3e-3) and n=4 T_init=0.20 seeds.
  4. md_hom_kcut8.csv     : Stronger Fourier 1D-band suppression check (--hom_kcut=8, wavelengths down to L/8)
                            at N=4096, T_init=0.04, gdot=3e-3, seeds 1..4.
"""
import concurrent.futures, os, subprocess, sys, time
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.dirname(HERE)
DATA_DIR = os.path.join(SUB_DIR, "data")
TMP_DIR = os.path.abspath(os.path.join(SUB_DIR, "..", ".tmp", "r2_checks"))
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(TMP_DIR, exist_ok=True)

ENV = os.environ.copy()
ENV.update({
    "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
    "TMPDIR": TMP_DIR,
})

def compile_bin(src, dst):
    if not os.path.exists(dst) or os.path.getmtime(src) > os.path.getmtime(dst):
        subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", src, "-o", dst, "-lm"], check=True)

def run_job(item):
    tag, cmd = item
    t0 = time.time()
    subprocess.run(cmd, env=ENV, capture_output=True, text=True, check=True)
    return tag, time.time() - t0

def run_epm_round2():
    bin_epm = os.path.join(TMP_DIR, "epm_causal_test")
    compile_bin(os.path.join(HERE, "epm_causal_test.cpp"), bin_epm)

    ma_jobs, ma_files = [], []
    for part, (s0, ns) in enumerate([(1, 4), (5, 4)]):
        fn = os.path.join(TMP_DIR, f"multiarrest_p{part}.csv")
        ma_files.append(fn)
        ma_jobs.append((f"multiarrest_p{part}", [
            bin_epm, "--test=multiarrest", "--L=256", "--w0=0.05", "--gdot=1e-3",
            "--dt=0.05", "--gmax=1.18", f"--nseeds={ns}", f"--seed0={s0}",
            "--Rpad=8", "--K_max=8", f"--out={fn}"
        ]))

    win_specs = [
        ("w005_L128_g1e3",  128, 0.05, 1e-3, 0.05, 1.15, 12),
        ("w005_L128_g3e3",  128, 0.05, 3e-3, 0.05, 1.18, 12),
        ("w005_L128_g1e2",  128, 0.05, 1e-2, 0.05, 1.22, 12),
        ("w005_L256_g1e3",  256, 0.05, 1e-3, 0.05, 1.15,  8),
        ("w005_L512_g1e3",  512, 0.05, 1e-3, 0.05, 1.15,  4),
        ("w010_L128_g1e3",  128, 0.10, 1e-3, 0.05, 1.15, 12),
        ("w016_L128_g3e4",  128, 0.16, 3e-4, 0.05, 1.15,  8),
        ("w025_L128_g3e4",  128, 0.25, 3e-4, 0.05, 1.15,  8),
        ("w025_L128_g3e3",  128, 0.25, 3e-3, 0.05, 1.18, 10),
    ]
    win_jobs, win_files = [], []
    for lbl, L, w0, gdot, dt, gmax, ns in win_specs:
        fn = os.path.join(TMP_DIR, f"win_{lbl}.csv")
        win_files.append((lbl, fn))
        win_jobs.append((f"win_{lbl}", [
            bin_epm, "--test=window", f"--L={L}", f"--w0={w0}", f"--gdot={gdot}",
            f"--dt={dt}", f"--gmax={gmax}", f"--nseeds={ns}", "--seed0=1", f"--out={fn}"
        ]))

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        for tag, dt_s in ex.map(run_job, ma_jobs + win_jobs):
            print(f"  done {tag} ({dt_s:.1f}s)", flush=True)

    pd.concat([pd.read_csv(f) for f in ma_files], ignore_index=True)\
      .sort_values(["K_arrest", "seed"])\
      .to_csv(os.path.join(DATA_DIR, "epm_multiarrest.csv"), index=False)

    wdfs = []
    for lbl, fn in win_files:
        d = pd.read_csv(fn)
        d.insert(0, "regime", lbl)
        wdfs.append(d)
    pd.concat(wdfs, ignore_index=True)\
      .sort_values(["regime", "seed"])\
      .to_csv(os.path.join(DATA_DIR, "epm_window_diag.csv"), index=False)

def parse_md_traj(tf, T, gd, s, hom, kcut=4):
    td = pd.read_csv(tf)
    idx_pk = int(td["sigma"].idxmax())
    pk_sig = float(td["sigma"].iloc[idx_pk])
    g_pk = float(td["gamma"].iloc[idx_pk])
    el = td[(td.gamma >= 0.005) & (td.gamma <= 0.025)]
    G_el = float(np.polyfit(el.gamma, el.sigma, 1)[0])
    post = td[td.gamma >= 0.02]
    idx_dr = int((-post["dsigma_dgamma"]).idxmax())
    g_drop = float(td["gamma"].iloc[idx_dr])
    max_nsl = float(-td["dsigma_dgamma"].iloc[idx_dr])
    def drop_at(dg):
        sub = td[td.gamma >= g_pk + dg]
        return pk_sig - (float(sub["sigma"].iloc[0]) if len(sub) > 0 else float(td["sigma"].iloc[-1]))
    drop_max = pk_sig - float(td[td.gamma >= g_pk]["sigma"].min())
    def fcross(col, val):
        m = td[col] >= val
        return float(td["gamma"].iloc[int(m.idxmax())]) if m.any() else np.nan
    return {
        "N": 4096, "Tinit": T, "gdot": gd, "seed": s, "hom": hom,
        "pe0": float(td["pe"].iloc[0]), "G_el": G_el,
        "pk_sig": pk_sig, "g_pk": g_pk, "g_drop": g_drop,
        "max_nsl": max_nsl, "drop_amp_03": drop_at(0.03),
        "g_n15": fcross("len_d2_05", 12.0), "g_n40": fcross("len_d2_10", 12.0),
        "C1D_pk": float(td["C1D_d2"].iloc[idx_pk]), "C1D_max": float(td["C1D_d2"].max()),
        "drop_amp_02": drop_at(0.02), "drop_amp_05": drop_at(0.05), "drop_amp_max": drop_max,
        "hom_kcut": kcut,
    }

def run_md_round2():
    bin_md = os.path.join(TMP_DIR, "md_glass2d")
    compile_bin(os.path.join(HERE, "md_glass2d.cpp"), bin_md)
    cfg_dir = os.path.join(TMP_DIR, "cfgs")
    os.makedirs(cfg_dir, exist_ok=True)

    eq_jobs = []
    for T, sw, s_list in [(0.04, 2500, range(1, 9)), (0.20, 800, range(1, 5))]:
        for s in s_list:
            cf = os.path.join(cfg_dir, f"g_T{T:.2f}_s{s}.bin")
            if not os.path.exists(cf):
                eq_jobs.append((f"eq_T{T:.2f}_s{s}", [
                    bin_md, "--N=4096", f"--Tinit={T}", f"--sweeps={sw}",
                    f"--seed={s}", "--eq_only=1", f"--save_cfg={cf}"
                ]))
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        for tag, dt_s in ex.map(run_job, eq_jobs):
            print(f"  done {tag} ({dt_s:.1f}s)", flush=True)

    sh_jobs, trajs, k8_trajs = [], [], []
    for T, glist, s_list in [(0.04, [1e-3, 3e-3], range(1, 9)), (0.20, [3e-3], range(1, 5))]:
        for gd in glist:
            for s in s_list:
                for hom in [0, 1]:
                    cf = os.path.join(cfg_dir, f"g_T{T:.2f}_s{s}.bin")
                    tf = os.path.join(TMP_DIR, f"traj_T{T:.2f}_g{gd:.0e}_h{hom}_s{s}.csv")
                    trajs.append((T, gd, s, hom, tf))
                    if not os.path.exists(tf):
                        sh_jobs.append((f"sh_T{T:.2f}_g{gd:.0e}_h{hom}_s{s}", [
                            bin_md, "--N=4096", f"--Tinit={T}", f"--gdot={gd}", "--dt=0.004", "--gmax=0.165",
                            f"--seed={s}", f"--hom={hom}", f"--load_cfg={cf}", f"--traj={tf}"
                        ]))
    for s in [1, 2, 3, 4]:
        cf = os.path.join(cfg_dir, f"g_T0.04_s{s}.bin")
        tf = os.path.join(TMP_DIR, f"traj_k8_s{s}.csv")
        k8_trajs.append((s, tf))
        if not os.path.exists(tf):
            sh_jobs.append((f"k8_s{s}", [
                bin_md, "--N=4096", "--Tinit=0.04", "--gdot=3e-3", "--dt=0.004", "--gmax=0.165",
                f"--seed={s}", "--hom=1", "--hom_kcut=8", f"--load_cfg={cf}", f"--traj={tf}"
            ]))

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        for tag, dt_s in ex.map(run_job, sh_jobs):
            print(f"  done {tag} ({dt_s:.1f}s)", flush=True)

    ext_rows = []
    for T, gd, s, hom, tf in trajs:
        r = parse_md_traj(tf, T, gd, s, hom, 4)
        r.pop("hom_kcut")
        ext_rows.append(r)
    pd.DataFrame(ext_rows).sort_values(["Tinit", "gdot", "seed", "hom"])\
      .to_csv(os.path.join(DATA_DIR, "md_hom_paired_ext.csv"), index=False)

    k8_rows = [parse_md_traj(tf, 0.04, 0.003, s, 1, 8) for s, tf in k8_trajs]
    pd.DataFrame(k8_rows).sort_values(["seed"])\
      .to_csv(os.path.join(DATA_DIR, "md_hom_kcut8.csv"), index=False)

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    if mode in ("all", "epm"):
        run_epm_round2()
    if mode in ("all", "md"):
        run_md_round2()
    print("ROUND-2 CHECKS COMPLETE!")
