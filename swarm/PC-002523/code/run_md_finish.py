#!/usr/bin/env python3
"""
Fast (~90s on 2 cores) completion of MD size-scaling (N=256..22500), dt/RK4 convergence,
T=0.20 hom=1 baseline, and steady-state HB check, then unified analysis of ALL MD trajectories
(including the already-completed N=4096 T_init x gdot matrix) into submission/PC-002523/data/.
"""
import concurrent.futures, glob, json, os, subprocess, time
import numpy as np, pandas as pd
from scipy.optimize import curve_fit

ROOT = ""
BIN = f"{ROOT}/.tmp/PC-002523/md_glass2d"
OUT = f"{ROOT}/.tmp/PC-002523/md_suite"
CFG = f"{OUT}/cfgs"
DATA_OUT = f"{ROOT}/submission/PC-002523/data"
os.makedirs(DATA_OUT, exist_ok=True)

ENV = os.environ.copy()
ENV.update({
    "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
    "TMPDIR": f"{ROOT}/.tmp/PC-002523",
})

jobs = []
def add(tag, N, T, s, gdot, dt=0.004, gmax=0.17, hom=0, rk4=0):
    tf = f"{OUT}/traj_{tag}.csv"
    if os.path.exists(tf) and os.path.getsize(tf) > 500:
        return
    cfile = f"{CFG}/glass_N{N}_T{T:.2f}_s{s}.bin"
    cmd = [BIN, f"--N={N}", f"--Tinit={T}", f"--gdot={gdot}", f"--dt={dt}", f"--gmax={gmax}",
           f"--seed={s}", f"--hom={hom}", f"--rk4={rk4}", f"--load_cfg={cfile}", f"--traj={tf}"]
    jobs.append((tag, cmd))

# 1. Finish hom=1 at T=0.20 (T=0.04 and T=0.10 already done!) + multi-seed N=4096 T=0.04/0.20 g=3e-3
add("N4096_T0.20_g3e-03_h1_s1", 4096, 0.20, 1, 3e-3, gmax=0.17, hom=1)
for T in [0.04, 0.20]:
    for s in [2, 3]:
        add(f"N4096_T{T:.2f}_g3e-03_h0_s{s}", 4096, T, s, 3e-3, gmax=0.17)
        add(f"N4096_T{T:.2f}_g1e-02_h0_s{s}", 4096, T, s, 1e-2, gmax=0.18)

# 2. System-size scaling N in {256, 512, 1024, 10000, 22500} at gdot=3e-3 (and 1e-2 for 10000/22500)
for N, ns in [(256, 3), (512, 3), (1024, 3)]:
    for T in [0.04, 0.20]:
        for s in range(1, ns + 1):
            add(f"size_N{N}_T{T:.2f}_g3e-03_h0_s{s}", N, T, s, 3e-3, gmax=0.17)
for T in [0.04, 0.20]:
    add(f"size_N10000_T{T:.2f}_g3e-03_h0_s1", 10000, T, 1, 3e-3, gmax=0.16)
    add(f"size_N10000_T{T:.2f}_g3e-03_h0_s2", 10000, T, 2, 3e-3, gmax=0.16)
    add(f"size_N10000_T{T:.2f}_g1e-02_h0_s1", 10000, T, 1, 1e-2, gmax=0.18)
    add(f"size_N22500_T{T:.2f}_g3e-03_h0_s1", 22500, T, 1, 3e-3, gmax=0.15)
    add(f"size_N22500_T{T:.2f}_g1e-02_h0_s1", 22500, T, 1, 1e-2, gmax=0.18)

# 3. dt / RK4 convergence at N=4096, T=0.04, gdot=3e-3 (seed 1)
add("dtconv_N4096_T0.04_g3e-03_dt002_s1", 4096, 0.04, 1, 3e-3, dt=0.002, gmax=0.17)
add("dtconv_N4096_T0.04_g3e-03_rk4_s1", 4096, 0.04, 1, 3e-3, dt=0.004, rk4=1, gmax=0.17)

# 4. Steady-state Herschel-Bulkley flow curve (N=1024, T=0.20, gmax=1.6)
for gdot in [3e-3, 1e-2, 3e-2, 1e-1]:
    add(f"hb_N1024_T0.20_g{gdot:.0e}_s1", 1024, 0.20, 1, gdot, gmax=1.6)

def run1(item):
    tag, cmd = item
    t0 = time.time()
    p = subprocess.run(cmd, env=ENV, capture_output=True, text=True)
    return tag, time.time() - t0, p.returncode, p.stdout.strip()

print(f"Running {len(jobs)} surgical MD runs on 2 cores...", flush=True)
t0 = time.time()
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
    for idx, (tag, dt, rc, out) in enumerate(ex.map(run1, jobs), 1):
        print(f"  [{idx}/{len(jobs)}] {tag} ({dt:.1f}s rc={rc})", flush=True)
print(f"MD SURGICAL RUNS DONE in {time.time()-t0:.1f}s!", flush=True)

# Unified parsing of ALL traj_*.csv in md_suite/
import re
summary = []
for fn in sorted(glob.glob(f"{OUT}/traj_*.csv")):
    tag = os.path.basename(fn).replace("traj_", "").replace(".csv", "")
    # Parse metadata from tag
    mN = re.search(r"N(\d+)", tag)
    mT = re.search(r"T([0-9.]+)", tag)
    mg = re.search(r"g([0-9.eE+-]+)", tag)
    ms = re.search(r"_s(\d+)", tag)
    if not (mN and mT):
        continue
    N = int(mN.group(1))
    L = np.sqrt(N)
    T = float(mT.group(1))
    aqs = 1 if "AQS" in tag else 0
    gdot = 0.0 if aqs else (float(mg.group(1)) if mg else np.nan)
    hom = 1 if ("_h1_" in tag or "_hom1_" in tag) else 0
    seed = int(ms.group(1)) if ms else 1
    dt_v = 0.002 if "dt002" in tag else 0.004
    rk4 = 1 if "rk4" in tag else 0
    td = pd.read_csv(fn)
    if len(td) < 10:
        continue
    idx_pk = int(td["sigma"].idxmax())
    pk_sig = float(td["sigma"].iloc[idx_pk])
    g_pk = float(td["gamma"].iloc[idx_pk])
    el = td[(td.gamma >= 0.005) & (td.gamma <= 0.025)]
    G_el = float(np.polyfit(el.gamma, el.sigma, 1)[0]) if len(el) >= 3 else np.nan
    post_el = td[td.gamma >= 0.02]
    idx_dr = int((-post_el["dsigma_dgamma"]).idxmax())
    g_drop = float(td["gamma"].iloc[idx_dr])
    max_nsl = float(-td["dsigma_dgamma"].iloc[idx_dr])
    # Extract nucleation & spanning at len15 >= 12, len15 >= 16, len40 >= 12, spans_15, spans_40
    # Note: columns in traj csv: gamma,t,pe,sigma,dsigma_dgamma,mean_d2min,mean_una2,len_d2_05(=len15),aniso_05,spans_05,len_d2_10(=len40),aniso_10,spans_10,C1D_d2,B1D_d2,IPR_d2,C1D_win,IPR_win,act_frac_05
    def first_cross(col, val):
        m = td[col] >= val
        if not m.any():
            return np.nan, np.nan, np.nan, np.nan
        idx = int(m.idxmax())
        return float(td["gamma"].iloc[idx]), float(td["dsigma_dgamma"].iloc[idx]), float(td["C1D_d2"].iloc[idx]), float(td["IPR_d2"].iloc[idx])

    g_n15_12, sl_n15, c1d_n15, ipr_n15 = first_cross("len_d2_05", 12.0)
    g_n15_16, _, _, _ = first_cross("len_d2_05", 16.0)
    g_n40_12, sl_n40, c1d_n40, ipr_n40 = first_cross("len_d2_10", 12.0)
    g_sp15, _, c1d_sp15, _ = first_cross("spans_05", 1.0)
    g_sp40, _, c1d_sp40, _ = first_cross("spans_10", 1.0)
    # Also precursor threshold-free metrics: IPR_win peak and C1D_d2 at peak vs max
    idx_ipr_w = int(td["IPR_win"].idxmax()) if "IPR_win" in td.columns else idx_pk
    g_ipr_w = float(td["gamma"].iloc[idx_ipr_w])
    c1d_pk = float(td["C1D_d2"].iloc[idx_pk])
    ipr_pk = float(td["IPR_d2"].iloc[idx_pk])
    c1d_max = float(td["C1D_d2"].max())
    g_c1d_max = float(td["gamma"].iloc[int(td["C1D_d2"].idxmax())])
    ss_sub = td[td.gamma >= 0.8]
    sig_ss = float(ss_sub["sigma"].mean()) if len(ss_sub) >= 5 else np.nan
    prop_t15 = (g_sp15 - g_n15_12) / gdot if (gdot > 0 and np.isfinite(g_sp15) and np.isfinite(g_n15_12)) else np.nan
    summary.append({
        "tag": tag, "N": N, "L": L, "Tinit": T, "gdot": gdot, "aqs": aqs, "hom": hom,
        "dt": dt_v, "rk4": rk4, "seed": seed, "pe0": float(td["pe"].iloc[0]), "G_el": G_el,
        "pk_sig": pk_sig, "g_pk": g_pk, "g_drop": g_drop, "max_nsl": max_nsl,
        "g_n15_12": g_n15_12, "g_n15_16": g_n15_16, "g_n40_12": g_n40_12,
        "g_sp15": g_sp15, "g_sp40": g_sp40, "sl_n15": sl_n15, "sl_n40": sl_n40,
        "C1D_n15": c1d_n15, "C1D_pk": c1d_pk, "C1D_sp15": c1d_sp15, "C1D_max": c1d_max,
        "g_C1D_max": g_c1d_max, "IPR_n15": ipr_n15, "IPR_pk": ipr_pk, "g_IPR_win_pk": g_ipr_w,
        "prop_t15": prop_t15, "sig_ss": sig_ss,
    })

df = pd.DataFrame(summary)
df["is_hb"] = df["tag"].str.startswith("hb_").astype(int)
df["prio"] = df["tag"].str.contains("_hom").astype(int)
df = (df.sort_values(["prio", "tag"])
        .drop_duplicates(subset=["N", "Tinit", "gdot", "aqs", "hom", "dt", "rk4", "seed", "is_hb"], keep="first")
        .drop(columns=["is_hb", "prio"])
        .sort_values(["Tinit", "N", "gdot", "hom", "seed"]))
df.to_csv(f"{DATA_OUT}/md_summary.csv", index=False)
print(f"\nExported {len(df)} MD trajectories to submission/PC-002523/data/md_summary.csv!")

print("\n=== MD SUMMARY: N=4096 (L=64) ACROSS T_init, gdot, AND hom=0 vs hom=1 ===")
s4 = df[(df.N == 4096) & (~df.tag.str.startswith("dtconv"))]
for (T, gdot, aqs, hom), grp in s4.groupby(["Tinit", "gdot", "aqs", "hom"]):
    lbl = "AQS" if aqs else f"{gdot:.0e}"
    print(f"T={T:.2f} g={lbl:5s} hom={hom} (n={len(grp)}): pe0={grp.pe0.mean():.4f} G_el={grp.G_el.mean():5.2f} "
          f"pk_sig={grp.pk_sig.mean():.4f} g_pk={grp.g_pk.mean():.4f} g_dr={grp.g_drop.mean():.4f} nsl={grp.max_nsl.mean():5.2f} | "
          f"n15={grp.g_n15_12.mean():.4f}(sl={grp.sl_n15.mean():+5.2f}) n40={grp.g_n40_12.mean():.4f} sp15={grp.g_sp15.mean():.4f} | "
          f"C1D(n15/pk/max)={grp.C1D_n15.mean():.3f}/{grp.C1D_pk.mean():.3f}/{grp.C1D_max.mean():.3f} pt15={grp.prop_t15.mean():.1f}")

print("\n=== MD SYSTEM-SIZE SCALING (N=256..22500 at gdot=3e-3 and 1e-2) ===")
for T in [0.04, 0.20]:
    for gdot in [3e-3, 1e-2]:
        print(f"--- T={T:.2f}, gdot={gdot:.0e} ---")
        sub = df[(df.Tinit == T) & (np.isclose(df.gdot, gdot)) & (df.hom == 0) & (~df.tag.str.startswith("dtconv")) & (~df.tag.str.startswith("hb_"))]
        for N, grp in sub.groupby("N"):
            print(f"  N={N:5d} (L={grp.L.iloc[0]:5.1f}, n={len(grp)}): pe0={grp.pe0.mean():.4f} pk_sig={grp.pk_sig.mean():.4f} "
                  f"g_pk={grp.g_pk.mean():.4f} nsl={grp.max_nsl.mean():5.2f} n15={grp.g_n15_12.mean():.4f}(sl={grp.sl_n15.mean():+5.2f}) "
                  f"sp15={grp.g_sp15.mean():.4f} C1D(n15/pk/max)={grp.C1D_n15.mean():.3f}/{grp.C1D_pk.mean():.3f}/{grp.C1D_max.mean():.3f} pt15={grp.prop_t15.mean():.1f}")

print("\n=== MD DT & RK4 CONVERGENCE (N=4096, T=0.04, gdot=3e-3, seed 1) ===")
for tname in ["N4096_T0.04_g3e-03_h0_s1", "dtconv_N4096_T0.04_g3e-03_dt002_s1", "dtconv_N4096_T0.04_g3e-03_rk4_s1"]:
    r = df[df.tag == tname]
    if len(r) == 1:
        r = r.iloc[0]
        print(f"  {tname:36s}: pk_sig={r.pk_sig:.5f} g_pk={r.g_pk:.5f} g_dr={r.g_drop:.5f} nsl={r.max_nsl:.3f} n15={r.g_n15_12:.5f} sp15={r.g_sp15:.5f}")

print("\n=== MD STEADY-STATE HERSCHEL-BULKLEY (N=1024, T=0.20, gamma in [0.8, 1.6]) ===")
hb = df[df.tag.str.startswith("hb_")].sort_values("gdot")
for _, r in hb.iterrows():
    print(f"  gdot={r.gdot:.0e}: sig_ss={r.sig_ss:.4f}")
if len(hb) >= 3:
    popt, _ = curve_fit(lambda x, sy, A, n: sy + A * x**n, hb.gdot.values, hb.sig_ss.values, p0=[0.13, 0.5, 0.5], maxfev=10000)
    print(f"  MD HB fit: sig_y={popt[0]:.4f}, A={popt[1]:.4f}, n={popt[2]:.3f}")
