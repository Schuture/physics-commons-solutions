#!/usr/bin/env python3
"""
Revision experiment driver (2 CPU cores, ~15 min total):
Generates all new causal-isolation, extended size-scaling, and paired MD datasets
directly in submission/data/:
  1. epm_causal_arrest.csv  : 2D EPM nucleus-arrest counterfactual + matched random-patch control
                              + spatial stress-drop attribution across brittle, moderate, fast-rate,
                              and poorly annealed diffuse regimes.
  2. epm_causal_seed.csv    : 2D EPM localized-line vs matched-scattered seed sufficiency test
                              (brittle w0=0.05 vs poorly annealed diffuse w0=0.25).
  3. epm_w003_scaling.csv   : Extended 2D/1D size scaling for w0=0.03 (L=64..512, gdot=1e-3, 3e-3)
                              and slow-rate w0=0.05 (gdot=1e-4, L=256, 512).
  4. md_hom_paired.csv      : Multi-seed (n=4) paired hom=0 vs hom=1 smooth-Fourier band suppression
                              at N=4096 for T_init=0.04 and T_init=0.20 (gdot=1e-3, 3e-3).
  5. md_causal_attrib.csv   : Multi-seed (n=4) MD spatial attribution + local nucleus-clamping vs
                              random-patch test at N=4096 for T_init=0.04 and T_init=0.20.
"""
import concurrent.futures, os, re, subprocess, sys, time
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.dirname(HERE)
DATA_DIR = os.path.join(SUB_DIR, "data")
TMP_DIR = os.path.abspath(os.path.join(SUB_DIR, "..", ".tmp", "rev"))
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(TMP_DIR, exist_ok=True)

ENV = os.environ.copy()
ENV.update({
    "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
    "TMPDIR": TMP_DIR,
})

def compile_if_needed(src, bin_path):
    if not os.path.exists(bin_path) or os.path.getmtime(src) > os.path.getmtime(bin_path):
        print(f"Compiling {os.path.basename(src)} -> {bin_path}", flush=True)
        subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", src, "-o", bin_path, "-lm"], check=True)

BIN_EPM = os.path.join(TMP_DIR, "epm_sim")
BIN_EPM_C = os.path.join(TMP_DIR, "epm_causal_test")
BIN_MD = os.path.join(TMP_DIR, "md_glass2d")
BIN_MD_C = os.path.join(TMP_DIR, "md_causal_test")

compile_if_needed(os.path.join(HERE, "epm_sim.cpp"), BIN_EPM)
compile_if_needed(os.path.join(HERE, "epm_causal_test.cpp"), BIN_EPM_C)
compile_if_needed(os.path.join(HERE, "md_glass2d.cpp"), BIN_MD)
compile_if_needed(os.path.join(HERE, "md_causal_test.cpp"), BIN_MD_C)

def run_cmd(item):
    tag, cmd = item
    t0 = time.time()
    p = subprocess.run(cmd, env=ENV, capture_output=True, text=True)
    dt = time.time() - t0
    if p.returncode != 0:
        print(f"FAIL {tag} (rc={p.returncode}): {p.stderr[:300]}", flush=True)
    return tag, dt, p.returncode, p.stdout

def run_epm_suites():
    print("\n=== STAGE 1: EPM CAUSAL ARREST, SEEDING, AND EXTENDED SCALING ===", flush=True)
    t_all = time.time()

    # 1A. Nucleus-arrest counterfactuals (parallelized per seed or batch across 2 cores)
    arrest_specs = [
        # (label, L, w0, gdot, dt, gmax, nseeds, Rpad)
        ("w005_L512_g1e3",  512, 0.05, 1e-3, 0.05, 1.15,  4, 8),
        ("w005_L256_g1e3",  256, 0.05, 1e-3, 0.05, 1.15, 10, 8),
        ("w005_L256_g3e3",  256, 0.05, 3e-3, 0.05, 1.18,  8, 8),
        ("w010_L256_g1e3",  256, 0.10, 1e-3, 0.05, 1.15,  6, 8),
        ("w005_L256_g3e2",  256, 0.05, 3e-2, 0.02, 1.35,  8, 8),
        ("w025_L128_g3e3",  128, 0.25, 3e-3, 0.05, 1.18, 10, 6),
        ("w025_L128_g1e3",  128, 0.25, 1e-3, 0.05, 1.15,  6, 6),
    ]
    arrest_jobs = []
    arrest_files = []
    for lbl, L, w0, gdot, dt, gmax, ns, rpad in arrest_specs:
        # Split into 2 halves so 2 cores stay balanced
        half = ns // 2
        for part, (s0, n_sub) in enumerate([(1, half), (1 + half, ns - half)]):
            fn = os.path.join(TMP_DIR, f"arrest_{lbl}_p{part}.csv")
            arrest_files.append((lbl, fn))
            if not (os.path.exists(fn) and os.path.getsize(fn) > 200):
                arrest_jobs.append((f"arrest_{lbl}_p{part}", [
                    BIN_EPM_C, "--test=arrest", f"--L={L}", f"--w0={w0}", f"--gdot={gdot}",
                    f"--dt={dt}", f"--gmax={gmax}", f"--nseeds={n_sub}", f"--seed0={s0}",
                    f"--Rpad={rpad}", f"--out={fn}"
                ]))

    # 1B. Localized-vs-scattered seed sufficiency tests
    seed_specs = [
        ("w005_L256_gs075", 256, 0.05, 1e-3, 0.05, 1.15, 10, 0.75, 10),
        ("w005_L256_gs072", 256, 0.05, 1e-3, 0.05, 1.15,  8, 0.72, 10),
        ("w025_L128_gs062", 128, 0.25, 3e-3, 0.05, 1.18, 10, 0.62, 10),
    ]
    seed_jobs = []
    seed_files = []
    for lbl, L, w0, gdot, dt, gmax, ns, gs, ks in seed_specs:
        fn = os.path.join(TMP_DIR, f"seed_{lbl}.csv")
        seed_files.append((lbl, fn))
        if not (os.path.exists(fn) and os.path.getsize(fn) > 200):
            seed_jobs.append((f"seed_{lbl}", [
                BIN_EPM_C, "--test=seed", f"--L={L}", f"--w0={w0}", f"--gdot={gdot}",
                f"--dt={dt}", f"--gmax={gmax}", f"--nseeds={ns}", "--seed0=1",
                f"--gam_seed={gs}", f"--k_seed={ks}", f"--out={fn}"
            ]))

    # 1C. Extended size scaling: w0=0.03 (L=64..512, gdot=1e-3, 3e-3) + w0=0.05 gdot=3e-4 (L=256, 512)
    scale_specs = []
    for L, ns in [(64, 16), (128, 12), (256, 8), (512, 4)]:
        for gdot in [1e-3, 3e-3]:
            for mode in ["2D", "1D"]:
                scale_specs.append((mode, L, 0.03, gdot, 0.05, ns))
    for L, ns in [(256, 8), (512, 4)]:
        for mode in ["2D", "1D"]:
            scale_specs.append((mode, L, 0.05, 3e-4, 0.05, ns))

    scale_jobs = []
    scale_files = []
    for mode, L, w0, gdot, dt, ns in scale_specs:
        fn = os.path.join(TMP_DIR, f"extscale_{mode}_L{L}_w{w0:.2f}_g{gdot:.0e}.csv")
        scale_files.append((mode, L, w0, gdot, fn))
        if not (os.path.exists(fn) and os.path.getsize(fn) > 200):
            scale_jobs.append((f"scale_{mode}_L{L}_w{w0}_g{gdot:.0e}", [
                BIN_EPM, f"--mode={mode}", f"--L={L}", f"--w0={w0}", f"--gdot={gdot}",
                f"--dt={dt}", "--gmax=1.20", f"--nseeds={ns}", f"--out={fn}"
            ]))

    all_epm_jobs = arrest_jobs + seed_jobs + scale_jobs
    print(f"Launching {len(all_epm_jobs)} EPM revision jobs on 2 cores...", flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        for i, (tag, dt_s, rc, _) in enumerate(ex.map(run_cmd, all_epm_jobs), 1):
            print(f"  [EPM {i}/{len(all_epm_jobs)}] {tag} ({dt_s:.1f}s rc={rc})", flush=True)

    # Aggregate arrest CSV
    dfs = []
    for lbl, fn in arrest_files:
        if os.path.exists(fn) and os.path.getsize(fn) > 100:
            d = pd.read_csv(fn)
            d.insert(0, "regime", lbl)
            dfs.append(d)
    if dfs:
        df_arr = pd.concat(dfs, ignore_index=True).sort_values(["regime", "seed"])
        df_arr.to_csv(os.path.join(DATA_DIR, "epm_causal_arrest.csv"), index=False)
        print(f"Saved epm_causal_arrest.csv ({len(df_arr)} rows)", flush=True)

    # Aggregate seed CSV
    dfs = []
    for lbl, fn in seed_files:
        if os.path.exists(fn) and os.path.getsize(fn) > 100:
            d = pd.read_csv(fn)
            d.insert(0, "regime", lbl)
            dfs.append(d)
    if dfs:
        df_sd = pd.concat(dfs, ignore_index=True).sort_values(["regime", "seed"])
        df_sd.to_csv(os.path.join(DATA_DIR, "epm_causal_seed.csv"), index=False)
        print(f"Saved epm_causal_seed.csv ({len(df_sd)} rows)", flush=True)

    # Aggregate extended scaling CSV (same summary schema as epm_size_scaling.csv)
    rows = []
    for mode, L, w0, gdot, fn in scale_files:
        if not (os.path.exists(fn) and os.path.getsize(fn) > 100):
            continue
        df = pd.read_csv(fn)
        n = len(df)
        res = {"mode": mode, "L": L, "w0": w0, "gdot": gdot, "n": n}
        for col in df.columns:
            if col in ("mode", "L", "w0", "gdot", "dt", "seed"):
                continue
            v = df[col].values.astype(float)
            if col.startswith("gam_") or col == "prop_time":
                vp = v[v > 0]
                res[col + "_valid"] = int(len(vp))
                res[col] = float(np.mean(vp)) if len(vp) > 0 else np.nan
                res[col + "_se"] = float(np.std(vp, ddof=1) / np.sqrt(len(vp))) if len(vp) > 1 else 0.0
            else:
                res[col] = float(np.mean(v))
                res[col + "_se"] = float(np.std(v, ddof=1) / np.sqrt(n)) if n > 1 else 0.0
        rows.append(res)
    if rows:
        df_sc = pd.DataFrame(rows).sort_values(["w0", "gdot", "mode", "L"])
        df_sc.to_csv(os.path.join(DATA_DIR, "epm_extended_scaling.csv"), index=False)
        print(f"Saved epm_extended_scaling.csv ({len(df_sc)} rows)", flush=True)
    print(f"STAGE 1 COMPLETE in {time.time() - t_all:.1f}s!", flush=True)

def run_md_suites():
    print("\n=== STAGE 2: MD MULTI-SEED PAIRED HOM=0/1 AND CAUSAL ATTRIBUTION ===", flush=True)
    t_all = time.time()
    cfg_dir = os.path.join(TMP_DIR, "md_cfgs")
    os.makedirs(cfg_dir, exist_ok=True)

    # Reuse already equilibrated seed=1 files if present
    for T, old_name in [(0.04, "test_N4096_T004_s1.bin"), (0.20, "test_N4096_T020_s1.bin")]:
        src = os.path.join(TMP_DIR, old_name)
        dst = os.path.join(cfg_dir, f"glass_N4096_T{T:.2f}_s1.bin")
        if os.path.exists(src) and not os.path.exists(dst):
            os.link(src, dst)

    # 2A. Equilibrate 4 independent seeds for T_init=0.04 and T_init=0.20 at N=4096
    eq_jobs = []
    for T, sweeps in [(0.04, 2500), (0.20, 800)]:
        for s in [1, 2, 3, 4]:
            cf = os.path.join(cfg_dir, f"glass_N4096_T{T:.2f}_s{s}.bin")
            if not os.path.exists(cf):
                eq_jobs.append((f"eq_T{T:.2f}_s{s}", [
                    BIN_MD, "--N=4096", f"--Tinit={T}", f"--sweeps={sweeps}",
                    f"--seed={s}", "--eq_only=1", f"--save_cfg={cf}"
                ]))
    if eq_jobs:
        print(f"Equilibrating {len(eq_jobs)} N=4096 glass configs on 2 cores...", flush=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
            for tag, dt_s, rc, out in ex.map(run_cmd, eq_jobs):
                print(f"  {tag} ({dt_s:.1f}s rc={rc}) {out.strip()}", flush=True)

    # 2B. Multi-seed paired hom=0 vs hom=1 at N=4096 (T=0.04: gdot=1e-3, 3e-3; T=0.20: gdot=3e-3; seeds 1..4)
    hom_jobs = []
    hom_trajs = []
    for T, glist in [(0.04, [1e-3, 3e-3]), (0.20, [3e-3])]:
        for gdot in glist:
            for s in [1, 2, 3, 4]:
                for hom in [0, 1]:
                    tag = f"N4096_T{T:.2f}_g{gdot:.0e}_h{hom}_s{s}"
                    tf = os.path.join(TMP_DIR, f"traj_hom_{tag}.csv")
                    hom_trajs.append((T, gdot, s, hom, tf))
                    if not (os.path.exists(tf) and os.path.getsize(tf) > 500):
                        cf = os.path.join(cfg_dir, f"glass_N4096_T{T:.2f}_s{s}.bin")
                        hom_jobs.append((tag, [
                            BIN_MD, "--N=4096", f"--Tinit={T}", f"--gdot={gdot}",
                            "--dt=0.004", "--gmax=0.165", f"--seed={s}", f"--hom={hom}",
                            f"--load_cfg={cf}", f"--traj={tf}"
                        ]))
    print(f"Running {len(hom_jobs)} paired hom=0/1 MD shear runs on 2 cores...", flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        for i, (tag, dt_s, rc, _) in enumerate(ex.map(run_cmd, hom_jobs), 1):
            if i % 4 == 0 or i == len(hom_jobs):
                print(f"  [MD hom {i}/{len(hom_jobs)}] {tag} ({dt_s:.1f}s rc={rc})", flush=True)

    # Parse paired hom trajectories cleanly
    hom_rows = []
    for T, gdot, s, hom, tf in hom_trajs:
        if not os.path.exists(tf):
            continue
        td = pd.read_csv(tf)
        idx_pk = int(td["sigma"].idxmax())
        pk_sig = float(td["sigma"].iloc[idx_pk])
        g_pk = float(td["gamma"].iloc[idx_pk])
        el = td[(td.gamma >= 0.005) & (td.gamma <= 0.025)]
        G_el = float(np.polyfit(el.gamma, el.sigma, 1)[0]) if len(el) >= 3 else np.nan
        post = td[td.gamma >= 0.02]
        idx_dr = int((-post["dsigma_dgamma"]).idxmax())
        g_drop = float(td["gamma"].iloc[idx_dr])
        max_nsl = float(-td["dsigma_dgamma"].iloc[idx_dr])
        sub_after = td[td.gamma >= g_pk + 0.03]
        sig_pk03 = float(sub_after["sigma"].iloc[0]) if len(sub_after) > 0 else float(td["sigma"].iloc[-1])
        drop_amp = pk_sig - sig_pk03
        def fcross(col, val):
            m = td[col] >= val
            return float(td["gamma"].iloc[int(m.idxmax())]) if m.any() else np.nan
        hom_rows.append({
            "N": 4096, "Tinit": T, "gdot": gdot, "seed": s, "hom": hom,
            "pe0": float(td["pe"].iloc[0]), "G_el": G_el,
            "pk_sig": pk_sig, "g_pk": g_pk, "g_drop": g_drop,
            "max_nsl": max_nsl, "drop_amp_03": drop_amp,
            "g_n15": fcross("len_d2_05", 12.0), "g_n40": fcross("len_d2_10", 12.0),
            "C1D_pk": float(td["C1D_d2"].iloc[idx_pk]), "C1D_max": float(td["C1D_d2"].max()),
        })
    df_hom = pd.DataFrame(hom_rows).sort_values(["Tinit", "gdot", "seed", "hom"])
    df_hom.to_csv(os.path.join(DATA_DIR, "md_hom_paired.csv"), index=False)
    print(f"Saved md_hom_paired.csv ({len(df_hom)} rows)", flush=True)

    # 2C. Multi-seed MD spatial attribution & local clamping null test (gdot=3e-3, T=0.04 & 0.20, seeds 1..4)
    attr_csv = os.path.join(DATA_DIR, "md_causal_attrib.csv")
    if os.path.exists(attr_csv):
        os.remove(attr_csv)
    attr_jobs = []
    attr_tmp_files = []
    for T in [0.04, 0.20]:
        for s in [1, 2, 3, 4]:
            cf = os.path.join(cfg_dir, f"glass_N4096_T{T:.2f}_s{s}.bin")
            of = os.path.join(TMP_DIR, f"md_attr_T{T:.2f}_s{s}.csv")
            attr_tmp_files.append(of)
            if not (os.path.exists(of) and os.path.getsize(of) > 100):
                attr_jobs.append((f"attr_T{T:.2f}_s{s}", [
                    BIN_MD_C, "--N=4096", f"--Tinit={T}", "--gdot=3e-3",
                    "--dt=0.004", "--gmax=0.165", f"--seed={s}", "--th_nuc=0.15", "--Rpad=1",
                    f"--load_cfg={cf}", f"--out={of}"
                ]))
    print(f"Running {len(attr_jobs)} MD causal-attribution jobs on 2 cores...", flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        for i, (tag, dt_s, rc, out) in enumerate(ex.map(run_cmd, attr_jobs), 1):
            print(f"  [MD attr {i}/{len(attr_jobs)}] {tag} ({dt_s:.1f}s rc={rc})", flush=True)
    dfs = [pd.read_csv(f) for f in attr_tmp_files if os.path.exists(f) and os.path.getsize(f) > 100]
    if dfs:
        df_at = pd.concat(dfs, ignore_index=True).sort_values(["Tinit", "gdot", "seed"])
        df_at.to_csv(attr_csv, index=False)
        print(f"Saved md_causal_attrib.csv ({len(df_at)} rows)", flush=True)
    print(f"STAGE 2 COMPLETE in {time.time() - t_all:.1f}s!", flush=True)

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    if mode in ("all", "epm"):
        run_epm_suites()
    if mode in ("all", "md"):
        run_md_suites()
    print("\nALL REVISION EXPERIMENTS COMPLETE!", flush=True)
