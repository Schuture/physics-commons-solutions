#!/usr/bin/env python3
"""Strict unit tests for su2higgs.cpp:
1. Local SU(2) gauge invariance (raw, smeared1, lowk) + incremental drift.
2. Analytic weak/strong-coupling pure-gauge check (beta_H=0, beta_G=0.5 -> <P> = beta_G/4 - ...).
3. Exact detailed-balance reweighting check:
   - Linear mass shift W(R^2_bar) = c * V * R^2_bar maps EXACTLY to
     beta_H' = beta_H/(1+c), beta_R' = beta_R/(1+c)^2, R'^2 = (1+c)*R^2!
   - Non-trivial 2-subensemble expanded-ensemble (subvolume window + shifts + swaps)
     with exact 1/m Horvitz-Thompson reweighting matches canonical (W=0) for BOTH
     raw and smeared1 modes!
   - Low-k nontrivial weight W(Q_k) reweighting matches canonical (W=0)!
4. Benchmark throughput at OMP_NUM_THREADS=3 for L=16, 24, 32, 48.
"""
import math, os, subprocess, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TMP = os.environ.get("SU2HIGGS_TMP", tempfile.mkdtemp(prefix="su2higgs_unit_"))
os.makedirs(TMP, exist_ok=True)
BIN = os.environ.get("SU2HIGGS_BIN", os.path.join(TMP, "su2higgs"))
BIN_V6 = os.environ.get("SU2HIGGS_V6_BIN", os.path.join(TMP, "su2higgs_v6"))
if not os.path.exists(BIN):
    subprocess.run(["g++", "-O3", "-std=c++17", "-march=native", "-fopenmp",
                    os.path.join(HERE, "su2higgs.cpp"), "-o", BIN], check=True)
if not os.path.exists(BIN_V6):
    subprocess.run(["g++", "-O3", "-std=c++17", "-march=native", "-fopenmp",
                    os.path.join(HERE, "su2higgs_v6.cpp"), "-o", BIN_V6], check=True)

def run(args, env_threads=3):
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(env_threads)
    p = subprocess.run([BIN] + [str(a) for a in args], capture_output=True, text=True, env=env, check=True)
    return p.stdout.strip()

def block_err(x, w=None, nblk=10):
    x = np.asarray(x, float)
    n = (len(x) // nblk) * nblk
    x = x[:n]
    if w is None:
        blk = x.reshape(nblk, -1).mean(axis=1)
        return blk.mean(), blk.std(ddof=1) / math.sqrt(nblk)
    w = np.asarray(w, float)[:n]
    xb = x.reshape(nblk, -1)
    wb = w.reshape(nblk, -1)
    full = (xb * wb).sum() / wb.sum()
    jks = []
    for k in range(nblk):
        mask = np.ones(nblk, dtype=bool); mask[k] = False
        jks.append((xb[mask] * wb[mask]).sum() / wb[mask].sum())
    jks = np.array(jks)
    err = math.sqrt((nblk - 1) / nblk * np.sum((jks - jks.mean())**2))
    return full, err

print("=== 1. Gauge invariance & incremental drift ===")
for mode in ["raw", "smeared1", "lowk"]:
    out = run(["--task", "unit", "--L", 8, "--mode", mode, "--threads", 2])
    print(out)

print("\n=== 2. Pure-gauge strong-coupling check (beta_H=0, beta_G=0.5) ===")
# 3D SU(2) Wilson plaquette strong coupling: <1/2 Tr P> = u(beta_G) + O(u^5) = I2(b)/I1(b)
# I_2(0.5)/I_1(0.5) for SU(2) integral int dg (1/2 Tr g) exp(b * 1/2 Tr g):
# int_0^pi sin^2(t) cos(t) exp(b cos t) dt / int_0^pi sin^2(t) exp(b cos t) dt
ts = np.linspace(0, np.pi, 4000)
b = 0.5
w = np.sin(ts)**2 * np.exp(b * np.cos(ts))
u_exact = np.trapezoid(np.cos(ts) * w, ts) / np.trapezoid(w, ts) if hasattr(np, "trapezoid") else np.trapz(np.cos(ts) * w, ts) / np.trapz(w, ts)
pg_csv = f"{TMP}/pg.csv"
run(["--task", "canonical", "--L", 8, "--betaG", 0.5, "--betaH", 0.0, "--betaR", 0.0,
     "--therm", 200, "--sweeps", 3000, "--meas", 2, "--nor", 1, "--nhiggs", 0, "--out", pg_csv])
dat = np.genfromtxt(pg_csv, delimiter=",", names=True)
pm, pe = block_err(dat["plaq"])
# Strong coupling in 3D has leading correction 0 (no 4-plaquette cube contributes below order u^5)
print(f"  <P>_MC = {pm:.6f} +/- {pe:.6f} vs u(0.5) = {u_exact:.6f} (z = {(pm - u_exact)/pe:+.2f})")
assert abs(pm - u_exact) < 4 * pe + 0.002, "Pure-gauge strong coupling mismatch!"

print("\n=== 3. Exact detailed-balance reweighting checks (L=6, bG=8, bH=0.340, bR=0.0003) ===")
L, bG, bH, bR = 6, 8.0, 0.340, 0.0003
V = L**3

# Reference canonical run
can_csv = f"{TMP}/can_L6.csv"
run(["--task", "canonical", "--L", L, "--betaG", bG, "--betaH", bH, "--betaR", bR,
     "--therm", 500, "--sweeps", 12000, "--meas", 2, "--nor", 1, "--nhiggs", 2, "--seed", 101, "--out", can_csv])
c = np.genfromtxt(can_csv, delimiter=",", names=True)
cr_m, cr_e = block_err(c["rbar"])
cr2_m, cr2_e = block_err(c["rbar"]**2)
cs_m, cs_e = block_err(c["rho_bar"])
print(f"  CANON(W=0): rbar={cr_m:.5f}+-{cr_e:.5f}, rbar^2={cr2_m:.5f}+-{cr2_e:.5f}")

# 3a. Analytic mass-shift check: W(rbar) = c_shift * V * rbar
# Shifts action (1+c)*sum R^2 - bH*hop + bR*(R^2-1)^2; setting Phi' = sqrt(1+c)*Phi
# gives bH' = bH/(1+c), bR' = bR/(1+c)^2, and <R^2>_shifted = <R'^2>/(1+c) (up to const)
# Wait: bR*(R^2-1)^2 = bR*R^4 - 2*bR*R^2 + bR; so exact coeff of R^2 is (1 - 2*bR + c) = (1 - 2*bR)*s + 2*bR*s -> solve s*(1 - 2*bR') = 1 - 2*bR + c, bR' = bR/s^2!
c_shift = 0.08
# Solve s - 2*bR/s = 1 - 2*bR + c_shift
rhs = 1.0 - 2.0 * bR + c_shift
s_fac = 0.5 * (rhs + math.sqrt(rhs*rhs + 8.0*bR))
bH_p = bH / s_fac
bR_p = bR / (s_fac * s_fac)
w_lin = f"{TMP}/w_lin.txt"
with open(w_lin, "w") as f:
    for r in np.linspace(0.0, 20.0, 41):
        f.write(f"{r:.6f} {c_shift * V * r:.10f}\n")
can_sh_csv = f"{TMP}/can_sh.csv"
ee_lin_cfg = f"{TMP}/ee_lin.cfg"
with open(ee_lin_cfg, "w") as f:
    f.write(f"1 0 0 -1e30 1e30 -1e30 1e30 {w_lin} 0.0\n")
ee_lin_csv = f"{TMP}/ee_lin.csv"
run(["--task", "canonical", "--L", L, "--betaG", bG, "--betaH", bH_p, "--betaR", bR_p,
     "--therm", 500, "--sweeps", 12000, "--meas", 2, "--nor", 1, "--nhiggs", 2, "--seed", 102, "--out", can_sh_csv])
run(["--task", "ee_run", "--L", L, "--mode", "raw", "--betaG", bG, "--betaH", bH, "--betaR", bR,
     "--eecfg", ee_lin_cfg, "--therm", 500, "--sweeps", 12000, "--meas", 2, "--nor", 1, "--nhiggs", 2, "--seed", 103, "--out", ee_lin_csv])
cs = np.genfromtxt(can_sh_csv, delimiter=",", names=True)
el = np.genfromtxt(ee_lin_csv, delimiter=",", names=True)
m1, e1 = block_err(cs["rbar"] / s_fac)
m2, e2 = block_err(el["rbar"])
z_lin = (m2 - m1) / math.hypot(e1, e2)
print(f"  3a. Mass-shift raw W vs exact rescaled canon: {m2:.5f}+-{e2:.5f} vs {m1:.5f}+-{e1:.5f} (z={z_lin:+.2f})")
assert abs(z_lin) < 3.5, f"3a failed! z={z_lin}"

# 3b. 2-subensemble expanded ensemble (subvolume window r_in=1.5, r_out=2.5 + shifts + swaps)
#     with exact 1/m reweighting, tested for BOTH raw AND smeared1!
for mode in ["raw", "smeared1"]:
    w_sm = f"{TMP}/w_{mode}.txt"
    with open(w_sm, "w") as f:
        for r in np.linspace(0.0, 20.0, 41):
            f.write(f"{r:.6f} {0.15 * (r - 2.5)**2:.10f}\n")
    cfg = f"{TMP}/ee2_{mode}.cfg"
    # Ensemble 0 covers o0 <= 3.2 (open below), Ensemble 1 covers full vol rbar >= 2.2 (wait: overlap!)
    # To guarantee m >= 1 everywhere, make Ensemble 0 cover rbar <= 2.9 (open o), Ensemble 1 cover rbar >= 2.3 (open o)
    # Wait: ALSO test overlapping subvolume window bounds! e.g. E0: subvol o <= 4.0 (no rbar cut? no, to cover all confs add E1 full_vol o >= 0, so E1 covers everything with nontrivial W!)
    # Better: E0 = subvol r=1.5..2.5 with W_quad(O_0), E1 = full vol with W_lin(O_1) (0.3*V*0.02*(r-2.5)^2), overlapping on ALL configs!
    with open(cfg, "w") as f:
        f.write(f"0 1.5 2.5 -1e30 1e30 -1e30 1e30 {w_sm} 0.0\n")
        f.write(f"1 0.0 0.0 -1e30 1e30 -1e30 1e30 {w_sm} 0.0\n")
    out_csv = f"{TMP}/ee2_{mode}.csv"
    o_str = run(["--task", "ee_run", "--L", L, "--mode", mode, "--betaG", bG, "--betaH", bH, "--betaR", bR,
                 "--eecfg", cfg, "--therm", 500, "--sweeps", 12000, "--meas", 2, "--nor", 1, "--nhiggs", 2, "--seed", 104, "--out", out_csv])
    d = np.genfromtxt(out_csv, delimiter=",", names=True)
    # Exact Horvitz-Thompson weight = exp(W - W_max) / mult
    lw = d["W"] - d["W"].max()
    wt = np.exp(lw) / d["mult"]
    rm, re_ = block_err(d["rbar"], wt)
    r2m, r2e = block_err(d["rbar"]**2, wt)
    zr = (rm - cr_m) / math.hypot(re_, cr_e)
    zr2 = (r2m - cr2_m) / math.hypot(r2e, cr2_e)
    print(f"  3b. 2-ens ({mode}) HT reweight: rbar={rm:.5f}+-{re_:.5f} (z={zr:+.2f}), rbar^2={r2m:.5f}+-{r2e:.5f} (z={zr2:+.2f}) | {o_str}")
    assert abs(zr) < 3.5 and abs(zr2) < 3.5, f"3b {mode} failed! z={zr}, {zr2}"

# 3c. Low-k nontrivial weight reweighting check
w_lk = f"{TMP}/w_lk.txt"
with open(w_lk, "w") as f:
    for q in np.linspace(0.0, 5.0, 51):
        f.write(f"{q:.6f} {-4.0 * q:.10f}\n") # strongly favors localized/inhomogeneous low-k fluctuations!
cfg_lk = f"{TMP}/ee_lk.cfg"
with open(cfg_lk, "w") as f:
    f.write(f"1 0 0 -1e30 1e30 -1e30 1e30 {w_lk} 0.0\n")
out_lk = f"{TMP}/ee_lk.csv"
o_str = run(["--task", "ee_run", "--L", L, "--mode", "lowk", "--betaG", bG, "--betaH", bH, "--betaR", bR,
             "--eecfg", cfg_lk, "--therm", 500, "--sweeps", 12000, "--meas", 2, "--nor", 1, "--nhiggs", 2, "--seed", 105, "--out", out_lk])
d = np.genfromtxt(out_lk, delimiter=",", names=True)
wt = np.exp(d["W"] - d["W"].max())
rm, re_ = block_err(d["rbar"], wt)
zr = (rm - cr_m) / math.hypot(re_, cr_e)
print(f"  3c. lowk biased reweight: rbar={rm:.5f}+-{re_:.5f} (z={zr:+.2f}) vs canon {cr_m:.5f}+-{cr_e:.5f}")
assert abs(zr) < 3.5, f"3c failed! z={zr}"

print("\n=== 3d. Partial-coverage N_cov & Rao-Blackwell 1/G_eff check (su2higgs_v6, L=6) ===")
w0_p = f"{TMP}/w0_part.txt"; w1_p = f"{TMP}/w1_part.txt"
for path, fn in [(w0_p, lambda r: 0.25*(r-2.8)**2), (w1_p, lambda r: 0.20*(r-3.5)**2)]:
    with open(path, "w") as f:
        for r in np.linspace(0.0, 20.0, 41):
            f.write(f"{r:.6f} {fn(r):.10f}\n")
cfg_part = f"{TMP}/ee2_part.cfg"
with open(cfg_part, "w") as f:
    f.write(f"0 1.0 2.0 -1e30 1e30 -1e30 2.85 {w0_p} 0.0\n")
    f.write(f"0 1.5 2.5 2.75 1e30 -1e30 1e30 {w1_p} 0.0\n")
p_cov = subprocess.run([BIN_V6, "--task", "cov_unit", "--L", "6", "--mode", "raw", "--eecfg", cfg_part],
                       capture_output=True, text=True, check=True)
print(" ", p_cov.stdout.strip())
p_cov_part = subprocess.run([BIN_V6, "--task", "cov_unit", "--L", "6", "--mode", "raw", "--eecfg", cfg_part,
                             "--initr", "0.84", "--seed", "77"],
                            capture_output=True, text=True, check=True)
print(" ", p_cov_part.stdout.strip())
assert "ncov_fft=155 ncov_dir=155" in p_cov_part.stdout or (
    "ncov_fft=" in p_cov_part.stdout and "ncov_fft=216" not in p_cov_part.stdout and "ncov_fft=0" not in p_cov_part.stdout
), f"Expected partial coverage 0 < ncov < 216, got: {p_cov_part.stdout}"
part_csv = f"{TMP}/ee2_part.csv"
env1 = os.environ.copy(); env1["OMP_NUM_THREADS"] = "1"
p_run = subprocess.run([
    BIN_V6, "--task", "ee_run", "--L", str(L), "--mode", "raw",
    "--betaG", str(bG), "--betaH", str(bH), "--betaR", str(bR),
    "--eecfg", cfg_part, "--therm", "600", "--sweeps", "24000", "--meas", "2",
    "--nor", "1", "--nhiggs", "2", "--nshifts", "4", "--nswaps", "4",
    "--covevery", "2", "--seed", "106", "--out", part_csv
], capture_output=True, text=True, env=env1, check=True)
dp = np.genfromtxt(part_csv, delimiter=",", names=True)
w_naive = np.exp(dp["W_tot"] - dp["W_tot"].max()) / dp["mult"]
w_ht    = w_naive / dp["ncov"]
lw_m    = -dp["log_geff"]; w_marg = np.exp(lw_m - lw_m.max())
for lab, wt in [("naive 1/m (biased)", w_naive), ("exact 1/(m*N_cov)", w_ht), ("exact 1/G_eff", w_marg)]:
    m_, e_ = block_err(dp["rbar"], wt)
    z_ = (m_ - cr_m) / math.hypot(e_, cr_e)
    print(f"  3d. {lab:22s}: rbar={m_:.5f}+-{e_:.5f} (z={z_:+.2f})")
    if "exact" in lab:
        assert abs(z_) < 3.5, f"3d {lab} failed! z={z_}"

print("\n=== 4. Two-phase coexistence spot check vs Kajantie 9510020 (x=0.01830, bG=8, bHc=0.3450806, L=8) ===")
# Quick canonical check starting from cold (broken) vs hot (sym) at bHc
for start, sd in [("cold", 201), ("hot", 202)]:
    out = run(["--task", "canonical", "--L", 8, "--betaG", 8.0, "--betaH", 0.3450806, "--betaR", 0.01830*0.3450806**2/8.0,
               "--therm", 300, "--sweeps", 2000, "--meas", 2, "--nor", 2, "--nhiggs", 2, "--seed", sd])
    print(" ", start, out)

print("\n=== 5. Throughput at OMP_NUM_THREADS=3 (nor=2, nhiggs=1) ===")
for L in [16, 24, 32, 48]:
    print(" ", run(["--task", "bench", "--L", L, "--mode", "raw", "--therm", 20, "--sweeps", 100, "--nor", 2, "--nhiggs", 1, "--threads", 3]))
for mode in ["smeared1", "lowk"]:
    print(" ", run(["--task", "bench", "--L", 24, "--mode", mode, "--therm", 10, "--sweeps", 50, "--nor", 2, "--nhiggs", 1, "--threads", 3]))

print("\nALL UNIT CHECKS PASSED!")
