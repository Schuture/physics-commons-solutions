#!/usr/bin/env python3
"""
Exact limiting-case validation suite for ebm_mhd:
  1. Linear MHD dispersion (fast, Alfven, slow waves) at oblique angle theta = 45 deg, beta = 0.5
  2. Exact nonlinear large-amplitude (A=1.5) circularly polarized Alfven wave propagation & energy conservation
  3. Exact linear EBM WKB (eps0=0.05) and non-WKB (eps0=1.0, 2.0, 3.0) radial expansion vs analytic 2x2 ODE
  4. Exact Derby (1978) / 6x6 MHD parametric decay instability growth rate (A=0.5, beta=0.1)
"""
import subprocess, json, math, os
import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(SCRIPT_DIR, "ebm_mhd")
TMP = os.path.join(os.environ.get("TMPDIR", ".tmp"), "ebm_val")
os.makedirs(TMP, exist_ok=True)

def run_ebm(args):
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    cmd = [BIN] + [str(a) for a in args]
    out = subprocess.check_output(cmd, env=env, text=True)
    for line in out.splitlines():
        if line.startswith("SUMMARY: "):
            return json.loads(line[len("SUMMARY: "):])
    raise RuntimeError("No SUMMARY line:\n" + out)

print("==========================================================")
print("TEST 1: Linear Oblique MHD Dispersion (theta=45 deg, beta=0.5)")
print("==========================================================")
gamma = 5.0 / 3.0
beta0 = 0.5
s2 = 0.5 * gamma * beta0
kx, ky = 1.0, 1.0
km = math.hypot(kx, ky)
cth = kx / km
disc = math.sqrt((1.0 + s2)**2 - 4.0 * s2 * cth**2)
speeds_exact = {
    1: ("Fast  ", math.sqrt(0.5 * (1.0 + s2 + disc))),
    2: ("Alfven", cth),
    3: ("Slow  ", math.sqrt(0.5 * (1.0 + s2 - disc))),
}
for mode, (name, v_ex) in speeds_exact.items():
    T_exact = 2.0 * math.pi / (km * v_ex)
    snap0 = f"{TMP}/lin_m{mode}_t0.csv"
    snap1 = f"{TMP}/lin_m{mode}_t1.csv"
    r0 = run_ebm(["--dim", 1, "--Nx", 64, "--kx_ob", kx, "--ky_ob", ky, "--beta0", beta0,
                  "--a_dot", 0.0, "--t_end", 0.0, "--ic", "lin_wave_test", "--wave_mode", mode,
                  "--A0", 1e-5, "--nu2", 0.0, "--nu4", 0.0, "--threads", 1, "--out_snap", snap0])
    r1 = run_ebm(["--dim", 1, "--Nx", 64, "--kx_ob", kx, "--ky_ob", ky, "--beta0", beta0,
                  "--a_dot", 0.0, "--t_end", T_exact, "--ic", "lin_wave_test", "--wave_mode", mode,
                  "--A0", 1e-5, "--nu2", 0.0, "--nu4", 0.0, "--cfl", 0.25, "--dt_max", 0.005,
                  "--threads", 1, "--out_snap", snap1])
    d0 = pd.read_csv(snap0)
    d1 = pd.read_csv(snap1)
    col = "Bz" if mode == 2 else "rho"
    y0 = d0[col].values - d0[col].values.mean()
    y1 = d1[col].values - d1[col].values.mean()
    rel_l2 = np.linalg.norm(y1 - y0) / np.linalg.norm(y0)
    f0 = np.fft.rfft(y0)[1]
    f1 = np.fft.rfft(y1)[1]
    dphi = np.angle(f1 / f0)
    v_num = v_ex * (1.0 - dphi / (2.0 * math.pi))
    rel_v = abs(v_num - v_ex) / v_ex
    print(f"  {name}: v_exact={v_ex:.8f}, v_num={v_num:.8f}, rel_speed_err={rel_v:.2e}, 1-period L2_err={rel_l2:.2e}, divB={r1['divB_err']:.1e}")

print("\n==========================================================")
print("TEST 2: Exact Nonlinear Circularly Polarized Alfven Wave (A=1.5, 5 periods)")
print("==========================================================")
T5 = 5.0 * 2.0 * math.pi
snap_cp0 = f"{TMP}/cp_t0.csv"
snap_cp5 = f"{TMP}/cp_t5.csv"
run_ebm(["--dim", 1, "--Nx", 128, "--kx_ob", 1.0, "--ky_ob", 0.0, "--beta0", 0.5,
         "--a_dot", 0.0, "--t_end", 0.0, "--ic", "cp_test", "--k_pkt", 1, "--A0", 1.5,
         "--nu2", 0.0, "--nu4", 0.0, "--threads", 1, "--out_snap", snap_cp0])
r_cp = run_ebm(["--dim", 1, "--Nx", 128, "--kx_ob", 1.0, "--ky_ob", 0.0, "--beta0", 0.5,
                "--a_dot", 0.0, "--t_end", T5, "--ic", "cp_test", "--k_pkt", 1, "--A0", 1.5,
                "--nu2", 0.0, "--nu4", 0.0, "--cfl", 0.25, "--dt_max", 0.005,
                "--threads", 1, "--out_snap", snap_cp5])
c0 = pd.read_csv(snap_cp0)
c5 = pd.read_csv(snap_cp5)
l2_by = np.linalg.norm(c5["By"].values - c0["By"].values) / np.linalg.norm(c0["By"].values)
dE_rel = abs(r_cp["final_Etot"] - r_cp["init_Etot"]) / r_cp["init_Etot"]
print(f"  5-period By L2 err={l2_by:.2e}, dE/E0={dE_rel:.2e}, CB={r_cp['final_CB']:.2e}, divB={r_cp['divB_err']:.1e}")

print("\n==========================================================")
print("TEST 3: Exact Linear EBM Expansion (WKB eps0=0.05 & Non-WKB eps0=1.0, 2.0, 3.0)")
print("==========================================================")
def analytic_ebm(eps0, a_val):
    s = math.log(a_val)
    M = np.array([[-1.0, 1j / eps0], [1j / eps0, 0.0]], dtype=complex)
    evals, evecs = np.linalg.eig(M)
    c = np.linalg.solve(evecs, np.array([1.0, -1.0], dtype=complex))
    u = c[0] * evecs[0, 0] * np.exp(evals[0] * s) + c[1] * evecs[0, 1] * np.exp(evals[1] * s)
    b = c[0] * evecs[1, 0] * np.exp(evals[0] * s) + c[1] * evecs[1, 1] * np.exp(evals[1] * s)
    zp, zm = u - b, u + b
    sc = (abs(zp)**2 - abs(zm)**2) / (abs(zp)**2 + abs(zm)**2)
    sr = (abs(u)**2 - abs(b)**2) / (abs(u)**2 + abs(b)**2)
    amp_norm = abs(b) * a_val
    return sc, sr, amp_norm

for eps0 in [0.05, 0.5, 1.0, 2.0, 3.0]:
    a_end = 4.0
    r = run_ebm(["--dim", 1, "--Nx", 64, "--kx_ob", 1.0, "--ky_ob", 0.0, "--beta0", 0.5,
                 "--a_dot", eps0, "--a_end", a_end, "--ic", "lin_oblique", "--A0", 1e-4,
                 "--nu2", 0.0, "--nu4", 0.0, "--cfl", 0.25, "--dt_max", 0.005, "--threads", 1])
    sc_ex, sr_ex, ar_ex = analytic_ebm(eps0, a_end)
    ar_num = r["final_A_rms"] / 1e-4
    print(f"  eps0={eps0:4.2f} (a=4): A/A0 num={ar_num:.6f} ex={ar_ex:.6f} (err={abs(ar_num-ar_ex)/ar_ex:.2e}) | "
          f"sc num={r['final_sc']:+.5f} ex={sc_ex:+.5f} | sr num={r['final_sr']:+.5f} ex={sr_ex:+.5f}")

print("\n==========================================================")
print("TEST 4: Exact Derby (1978) PDI Growth Rate (A=0.5, beta=0.1, k0=10)")
print("==========================================================")
ts_pdi = f"{TMP}/pdi_ts.csv"
r_pdi = run_ebm(["--dim", 1, "--Nx", 512, "--kx_ob", 1.0, "--ky_ob", 0.0, "--beta0", 0.1,
                 "--a_dot", 0.0, "--t_end", 5.0, "--ic", "cp_test", "--k_pkt", 10, "--A0", 0.5,
                 "--noise", 1e-6, "--seed", 123, "--nu2", 0.0, "--nu4", 1e-6,
                 "--cfl", 0.3, "--dt_max", 0.002, "--diag_every", 10, "--threads", 1, "--out_ts", ts_pdi])
df = pd.read_csv(ts_pdi)
mask = (df["drho_rms"] > 2e-5) & (df["drho_rms"] < 1e-2)
t_fit = df.loc[mask, "t"].values
y_fit = np.log(df.loc[mask, "drho_rms"].values)
slope, intercept = np.polyfit(t_fit, y_fit, 1)
gamma_num = slope / 10.0
s2_pdi = 0.5 * gamma * 0.1
def pdi_g(A, s2v, k):
    ik = 1j * k
    L = np.array([
        [ ik,      -ik,  0,  0,  0,  0],
        [-ik*s2v,   ik,  0,  0, -ik*A, 0],
        [  0,        0, ik, -1, ik, -1],
        [ -A,        A,  1, ik,  1, ik],
        [  0,    -ik*A, ik, -1, ik, -1],
        [  0,       -A,  1, ik,  1, ik],
    ], dtype=complex)
    return float(np.max(np.linalg.eigvals(L).real))
g_m18 = pdi_g(0.5, s2_pdi, 1.8)
g_max = max(pdi_g(0.5, s2_pdi, k) for k in np.linspace(1.5, 2.1, 200))
print(f"  PDI fit window: {len(t_fit)} pts, t in [{t_fit[0]:.2f}, {t_fit[-1]:.2f}]")
print(f"  gamma_sim / omega_A = {gamma_num:.5f} | exact(k=1.80) = {g_m18:.5f} | exact_max = {g_max:.5f} | rel_err = {abs(gamma_num - g_m18)/g_m18:.2e}")
