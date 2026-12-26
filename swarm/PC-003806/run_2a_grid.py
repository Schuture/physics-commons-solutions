#!/usr/bin/env python3
"""Stage 2A: Exact benchmarks + 2D axisymmetric Pop III disk+cavity LyA transfer grid."""
import subprocess, re, csv, os, time

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
os.makedirs(DATA, exist_ok=True)
ENV = dict(os.environ, OMP_NUM_THREADS="3")
FP = os.path.join(BASE, "fp2d_solver")
MC = os.path.join(BASE, "mcrt2d")

def run(cmd):
    p = subprocess.run(cmd, env=ENV, capture_output=True, text=True, check=True)
    return p.stdout.strip()

def parse_kv(line):
    d = {}
    for tok in line.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                d[k] = float(v)
            except ValueError:
                d[k] = v
    return d

def write_csv(path, rows):
    if not rows: return
    keys = []
    for r in rows:
        for k in r.keys():
            if k not in keys: keys.append(k)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)

t0 = time.time()
print("=== 1. 1D Sphere & Destruction & Recoil & Rs Benchmarks ===")
b_rows = []
for tau in [1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e12]:
    nHI = tau / (1e15 * 5.88e-13 * (1000/100)**-0.5)
    out = run([FP, "--mode", "sphere", "--Nr", "64", "--Nx", "96", "--R", "1e15",
               "--Rs_frac", "0.015625", "--nHI", str(nHI), "--T", "1000", "--p_d", "0", "--recoil", "0"])
    r = parse_kv(out); r["suite"] = "tau_sweep"; b_rows.append(r)

nHI10 = 1e10 / (1e15 * 5.88e-13 * (1000/100)**-0.5)
for pd in [0, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7]:
    out = run([FP, "--mode", "sphere", "--Nr", "64", "--Nx", "96", "--R", "1e15",
               "--Rs_frac", "0.015625", "--nHI", str(nHI10), "--T", "1000", "--p_d", str(pd), "--recoil", "0"])
    r = parse_kv(out); r["suite"] = "pd_sweep"; b_rows.append(r)

for tau in [1e8, 1e9, 1e10, 1e11, 1e12]:
    nHI = tau / (1e15 * 5.88e-13)
    out = run([FP, "--mode", "sphere", "--Nr", "64", "--Nx", "192", "--R", "1e15",
               "--Rs_frac", "0.015625", "--nHI", str(nHI), "--T", "100", "--p_d", "0", "--recoil", "1"])
    r = parse_kv(out); r["suite"] = "recoil_sweep"; b_rows.append(r)

for rs in [0.015625, 0.1, 0.3, 0.5, 0.8, 0.95]:
    out = run([FP, "--mode", "sphere", "--Nr", "128", "--Nx", "96", "--R", "1e15",
               "--Rs_frac", str(rs), "--nHI", str(nHI10), "--T", "1000", "--p_d", "0", "--recoil", "0"])
    r = parse_kv(out); r["suite"] = "rs_sweep"; b_rows.append(r)

# Lydion (2606.02711) uniform-cloud limit (nH=1e6, R=0.5 pc, plus lower N_HI clouds)
for nH, Rpc in [(1e6, 0.5), (1e6, 0.1), (1e6, 0.03), (1e5, 0.5)]:
    out = run([FP, "--mode", "sphere", "--Nr", "64", "--Nx", "96", "--R", str(Rpc*3.08568e18),
               "--Rs_frac", "0.05", "--nHI", str(nH), "--T", "1000", "--fH2", "1e-4",
               "--xHII", "1e-4", "--pd_micro", "1", "--recoil", "1"])
    r = parse_kv(out); r["suite"] = f"lydion_n{nH:.0e}_R{Rpc}"; b_rows.append(r)

# Slab spectrum comparison (FP vs brute-force MCRT xc=0)
nHI_s4 = 1e4 / (1e15 * 5.88e-13 * (1000/100)**-0.5)
r_fps = parse_kv(run([FP, "--mode", "slab", "--Nr", "64", "--Nx", "96", "--R", "1e15",
                      "--Rs_frac", "0.0", "--nHI", str(nHI_s4), "--T", "1000", "--p_d", "0", "--recoil", "0",
                      "--dump_spec", os.path.join(DATA, "fp_slab4.csv")]))
r_fps["suite"] = "slab4_fp"; b_rows.append(r_fps)
r_mcs = parse_kv(run([MC, "--mode", "slab", "--N", "10000", "--tau0", "1e4", "--T", "1000",
                      "--p_d", "0", "--xc", "0", "--recoil", "0",
                      "--dump_spec", os.path.join(DATA, "mc_slab4.csv")]))
r_mcs["suite"] = "slab4_mc_xc0"; b_rows.append(r_mcs)

write_csv(os.path.join(DATA, "bench_1d.csv"), b_rows)
print(f"  saved {len(b_rows)} 1D bench rows ({time.time()-t0:.1f}s)")

print("=== 2. 2D MCRT Velocity/Rotation/Outflow/Cavity-Bounce Suite ===")
mc_rows = []
for thc, vrot, vout, pd in [
    (0,  0,   0,  0),
    (20, 0,   0,  0),
    (20, 50,  0,  0),
    (20, 120, 0,  0),
    (20, 230, 0,  0),
    (20, 0,   20, 0),
    (20, 0,   50, 0),
    (20, 0,   100,0),
    (20, 230, 50, 0),
    (20, 0,   0,  1e-4),
    (35, 0,   0,  0),
]:
    out = run([MC, "--mode", "disk", "--N", "10000", "--r_in_au", "0.2", "--r_out_au", "200",
               "--r_src_au", "0.8", "--theta_c", str(thc), "--N_HI_pole", "1e17", "--fac", "20",
               "--T", "1000", "--xc", "2.0", "--v_rot_kms", str(vrot), "--v_out_kms", str(vout),
               "--p_d", str(pd)])
    r = parse_kv(out); r["N_phot"] = 10000; mc_rows.append(r)
# Core-skipping x_crit & photon-count convergence check on static cavity
for xc in [1.5, 2.0, 2.5]:
    out = run([MC, "--mode", "disk", "--N", "10000", "--r_in_au", "0.2", "--r_out_au", "200",
               "--r_src_au", "0.8", "--theta_c", "20", "--N_HI_pole", "1e17", "--fac", "20",
               "--T", "1000", "--xc", str(xc), "--v_rot_kms", "0", "--v_out_kms", "0"])
    r = parse_kv(out); r["suite"] = f"xc_conv_{xc}"; mc_rows.append(r)
for Np in [2000, 10000, 40000]:
    out = run([MC, "--mode", "disk", "--N", str(Np), "--r_in_au", "0.2", "--r_out_au", "200",
               "--r_src_au", "0.8", "--theta_c", "20", "--N_HI_pole", "1e17", "--fac", "20",
               "--T", "1000", "--xc", "2.0", "--v_rot_kms", "230", "--v_out_kms", "0"])
    r = parse_kv(out); r["suite"] = f"N_conv_{Np}"; mc_rows.append(r)
write_csv(os.path.join(DATA, "mcrt_2d_kinematics.csv"), mc_rows)
print(f"  saved {len(mc_rows)} 2D MCRT rows ({time.time()-t0:.1f}s)")

print("=== 3. Grid 1: Core Breakout Map (M* x N_HI_pole at theta_c=20 deg) ===")
g1 = []
for Ms in [20, 40, 60, 85, 120, 200]:
    for Np in [1e21, 3e21, 1e22, 3e22, 1e23, 3e23, 1e24, 3e24, 1e25, 1e26]:
        out = run([FP, "--mode", "disk", "--Nr", "36", "--Nt", "20", "--Nx", "64",
                   "--M_star", str(Ms), "--theta_c", "20", "--N_HI_pole", str(Np),
                   "--n_mid_1au", "1e12", "--fH2_pole", "1e-5", "--fH2_disk", "1e-3",
                   "--max_iter", "12000", "--tol", "1e-8"])
        r = parse_kv(out); r["Np_target"] = Np; g1.append(r)
        flag = "" if (abs(r['f_sum']-1.0)<0.05 and r['res']<1e-5) else " [WARN]"
        print(f"  M*={Ms:3d} Np_t={Np:.1e} -> Edd_out={r['Edd_out']:.3g} E50={r['E50']:.3g} f_sum={r['f_sum']:.4f} f_dest={r['f_dest']:.4f} res={r['res']:.1e} ({r['dt_s']:.1f}s){flag}")
write_csv(os.path.join(DATA, "grid1_Mstar_NHI.csv"), g1)

print("=== 4. Grid 2: Cavity Opening Angle & Polar Leakage (M*=60) ===")
g2 = []
for thc in [0, 10, 20, 30, 45]:
    for Np in [1e22, 1e23, 1e24, 1e25, 1e26]:
        out = run([FP, "--mode", "disk", "--Nr", "36", "--Nt", "20", "--Nx", "64",
                   "--M_star", "60", "--theta_c", str(thc), "--N_HI_pole", str(Np),
                   "--n_mid_1au", "1e12", "--fH2_pole", "1e-5", "--fH2_disk", "1e-3",
                   "--max_iter", "12000", "--tol", "1e-8"])
        r = parse_kv(out); r["Np_target"] = Np; g2.append(r)
write_csv(os.path.join(DATA, "grid2_thetac_leakage.csv"), g2)
print(f"  saved {len(g2)} Grid 2 rows ({time.time()-t0:.1f}s)")

print("=== 5. Grid 3: Microphysics Ablation & H2/T/Velocity/Geometry Sensitivity ===")
g3 = []
for Np in [1e22, 1e23, 1e24, 1e25, 1e26]:
    configs = [
        ("full",          ["--include_2p2s","1","--include_H2_line","1","--include_HI_coll","1"]),
        ("no_HI_coll",    ["--include_2p2s","1","--include_H2_line","1","--include_HI_coll","0"]),
        ("no_2p2s_no_H2", ["--include_2p2s","0","--include_H2_line","0","--include_HI_coll","0"]),
        ("fH2p_1e-2",     ["--fH2_pole","1e-2"]),
        ("Tpole_2000_fH2_1e-3", ["--T_pole","2000","--fH2_pole","1e-3"]),
        ("Tpole_300",     ["--T_pole","300"]),
        ("vout_50",       ["--v_out_kms","50"]),
        ("vout_100",      ["--v_out_kms","100"]),
        ("vinfall_0.5",   ["--v_infall","0.5"]),
        ("recoil_off",    ["--recoil","0"]),
        ("xi_thin_1.0",   ["--xi_thin","1.0"]),
        ("xi_thin_2.0",   ["--xi_thin","2.0"]),
        ("smooth_wall",   ["--cavity_mode","smooth"]),
    ]
    if Np in [1e22, 1e24, 1e26]:
        configs += [("rsrc_0.4", ["--r_src_au","0.4"]), ("rsrc_1.6", ["--r_src_au","1.6"])]
    for label, extra in configs:
        out = run([FP, "--mode", "disk", "--Nr", "36", "--Nt", "20", "--Nx", "64",
                   "--M_star", "60", "--theta_c", "20", "--N_HI_pole", str(Np),
                   "--n_mid_1au", "1e12", "--fH2_pole", "1e-5", "--fH2_disk", "1e-3",
                   "--max_iter", "12000", "--tol", "1e-8"] + extra)
        r = parse_kv(out); r["Np_target"] = Np; r["variant"] = label; g3.append(r)
write_csv(os.path.join(DATA, "grid3_ablation.csv"), g3)
print(f"  saved {len(g3)} Grid 3 rows ({time.time()-t0:.1f}s)")

print("=== 6. Grid 4: 2D Spatial/Frequency Convergence + Full 2D Maps ===")
g4 = []
for Np in [1e22, 1e24]:
    for Nr, Nt, Nx in [(24,16,48), (36,20,64), (54,28,80), (72,36,96)]:
        out = run([FP, "--mode", "disk", "--Nr", str(Nr), "--Nt", str(Nt), "--Nx", str(Nx),
                   "--M_star", "60", "--theta_c", "20", "--N_HI_pole", str(Np),
                   "--n_mid_1au", "1e12", "--fH2_pole", "1e-5", "--fH2_disk", "1e-3",
                   "--max_iter", "10000", "--tol", "1e-7"])
        r = parse_kv(out); r["Np_target"] = Np; g4.append(r)
        print(f"  CONV Np={Np:.0e} ({Nr},{Nt},{Nx}) -> Edd_out={r['Edd_out']:.4g} E50={r['E50']:.4g} f_sum={r['f_sum']:.5f} ({r['dt_s']:.1f}s)")
write_csv(os.path.join(DATA, "grid4_convergence_2d.csv"), g4)

# Dump two representative full 2D maps for plotting
for Np, tag in [(1e22, "N22"), (1e24, "N24"), (1e26, "N26")]:
    run([FP, "--mode", "disk", "--Nr", "54", "--Nt", "28", "--Nx", "80",
         "--M_star", "60", "--theta_c", "20", "--N_HI_pole", str(Np),
         "--n_mid_1au", "1e12", "--fH2_pole", "1e-5", "--fH2_disk", "1e-3",
         "--max_iter", "10000", "--tol", "1e-7",
         "--dump_map", os.path.join(DATA, f"map_M60_th20_{tag}.csv"),
         "--dump_prof", os.path.join(DATA, f"prof_M60_th20_{tag}.csv")])

print(f"=== ALL STAGE 2A COMPLETE in {time.time()-t0:.1f}s ===")
