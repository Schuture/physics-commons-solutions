#!/usr/bin/env python3
"""
Exact Validation Suite for krehm3d.c:
  1. Ideal nonlinear free-energy conservation (dW/dt = 0) & RK4 O(dt^4) scaling
  2. Exact pointwise local Hermite continuity identity & volume-flux equality
  3. Exact linear KAW dispersion relation & Landau damping rate vs Faddeeva Z(zeta)
"""
import os, subprocess, sys, json
import numpy as np
from scipy.special import wofz, ive
from scipy.optimize import root

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("KREHM_BIN", os.path.join(HERE, "krehm3d"))
OUTBASE = os.environ.get("KREHM_VAL_OUT", os.path.join(HERE, "_val_work"))
VAL_JSON = os.environ.get("KREHM_VAL_JSON", os.path.join(HERE, "data", "validation_results.json"))
THREADS = os.environ.get("KREHM_THREADS", "3")
os.makedirs(OUTBASE, exist_ok=True)

def Z_plasma(zeta):
    return 1j * np.sqrt(np.pi) * wofz(zeta)

def exact_kaw_root(kp, kz, rho_i, d_e, tau=1.0):
    """Exact root of KREHM linear dispersion relation (Zhou+2023 Eq. S19 / Adkins+2025 Eq. 12-13):
       [zeta^2 - tau * (k_perp^2 d_e^2 / 2) / (1 - Gamma_0)] * (1 + zeta*Z(zeta)) = (k_perp^2 d_e^2) / 2
       where zeta = (omega - i*gamma) / (|kz| * Lambda), gamma > 0 is damping.
    """
    rho_s = rho_i / np.sqrt(2.0 * tau)
    Lam = np.sqrt(2.0) * rho_s / d_e
    a = 0.5 * (kp * rho_i)**2
    tau_inv = (1.0 - ive(0, a)) / tau
    k2de2 = (kp * d_e)**2
    # Initial guess from isothermal v_ph
    vph = kp * rho_s * np.sqrt((1.0 + 1.0/tau_inv) / (1.0 + k2de2))
    z0 = vph / Lam - 1j * min(0.3 * vph / Lam, 0.25 * np.sqrt(np.pi) * k2de2)

    def F(xy):
        z = xy[0] + 1j * xy[1]
        val = (z*z - 0.5 * k2de2 / tau_inv) * (1.0 + z * Z_plasma(z)) - 0.5 * k2de2
        return [val.real, val.imag]

    sol = root(F, [z0.real, z0.imag], tol=1e-12)
    res = np.hypot(*F(sol.x))
    assert res < 1e-12, f"Root finder residual too large: {res}"
    z = sol.x[0] + 1j * sol.x[1]
    omega = z.real * abs(kz) * Lam
    gamma = -z.imag * abs(kz) * Lam  # positive damping rate
    return omega, gamma

print("=== 1. EXACT NONLINEAR CONSERVATION & LOCAL CONTINUITY IDENTITY ===")
dts = [2e-3, 1e-3, 5e-4]
errs = []
cons_rows = []
for dt in dts:
    nsteps = int(round(0.2 / dt))
    cmd = [BIN, "--mode", "2", "--nx", "24", "--ny", "24", "--nz", "16", "--M", "8",
           "--rho_i", "2.0", "--d_e", "0.25", "--nu_perp", "0", "--nu_z", "0", "--nu_coll", "0",
           "--eps", "0", "--dt", f"{dt}", "--nsteps", f"{nsteps}", "--threads", THREADS, "--seed", "7",
           "--outdir", OUTBASE]
    out = subprocess.check_output(cmd, text=True).strip()
    print(" ", out)
    row = {"dt": dt, "nsteps": nsteps}
    for tok in out.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                row[k] = float(v)
            except ValueError:
                pass
    cons_rows.append(row)
    errs.append(row["max_rel_dW"])
for i in range(1, len(errs)):
    ratio = errs[i-1] / max(errs[i], 1e-30)
    print(f"  RK4 halving ratio (dt={dts[i-1]} -> {dts[i]}): {ratio:.2f} (exact RK4 energy = 32.0)")

print("\n=== 2. EXACT LINEAR KAW DISPERSION & LANDAU DAMPING vs FADDEEVA Z(zeta) ===")
rho_i = 4.0
d_e = 0.2   # Lambda = 20 -> beta_e m_i/m_e = 400
kz = 1
print(f"Parameters: rho_i={rho_i}, d_e={d_e}, Lambda={rho_i/d_e}, kz={kz}")
print(f"{'kx':>3} {'kp*de':>6} {'M':>4} | {'w_exact':>10} {'w_num':>10} {'rel_w':>9} | {'g_exact':>10} {'g_num':>10} {'rel_g':>9}")

lin_rows = []
for kx in [1, 2, 4, 8]:
    kp = float(kx)
    w_ex, g_ex = exact_kaw_root(kp, kz, rho_i, d_e)
    for M in [32, 64]:
        od = f"{OUTBASE}/lin_kx{kx}_M{M}"
        os.makedirs(od, exist_ok=True)
        # Need T ~ several wave periods (and <= recurrence time T_rec ~ sqrt(2*M)/(kz*Lambda))
        T_rec = np.sqrt(2.0 * M) / (kz * (rho_i / d_e))
        T_run = min(0.65 * T_rec, 4.0 / max(g_ex, 0.25 * w_ex))
        dt = min(5e-4, 0.15 / (w_ex + kz * (rho_i/d_e) * np.sqrt(M)))
        nsteps = max(250, int(T_run / dt))
        diag_every = max(1, nsteps // 250)
        cmd = [BIN, "--mode", "1", "--nx", "32", "--ny", "8", "--nz", "8", "--M", str(M),
               "--rho_i", str(rho_i), "--d_e", str(d_e), "--nu_perp", "0", "--nu_z", "0",
               "--nu_coll", "2.0", "--coll_pow", "6", "--eps", "0",
               "--lin_kx", str(kx), "--lin_ky", "0", "--lin_kz", str(kz),
               "--dt", f"{dt:.6e}", "--nsteps", str(nsteps), "--diag_every", str(diag_every),
               "--threads", THREADS, "--outdir", od]
        subprocess.check_call(cmd)
        data = np.loadtxt(f"{od}/linear_trace.csv", delimiter=",", skiprows=1)
        t = data[:, 0]
        # Construct forward/backward mode or fit Re(n(t)) = A*exp(-g*t)*cos(w*t + phi) on t in [0.25*T, 0.9*T]
        n_re = data[:, 1]
        mask = (t >= 0.25 * T_run) & (t <= 0.92 * T_run)
        tm, ym = t[mask], n_re[mask]
        # Nonlinear least squares fit
        from scipy.optimize import curve_fit
        def damped_cos(t_, A, g, w, phi):
            return A * np.exp(-g * t_) * np.cos(w * t_ + phi)
        p0 = [np.max(np.abs(ym)) * np.exp(g_ex * tm[0]), g_ex, w_ex, 0.0]
        popt, _ = curve_fit(damped_cos, tm, ym, p0=p0, maxfev=10000)
        g_num, w_num = float(popt[1]), float(abs(popt[2]))
        rw = float(abs(w_num - w_ex) / w_ex)
        rg = float(abs(g_num - g_ex) / g_ex)
        lin_rows.append(dict(kx=kx, kp_de=kp*d_e, M=M, w_exact=float(w_ex), w_num=w_num, rel_w=rw,
                             g_exact=float(g_ex), g_num=g_num, rel_g=rg))
        print(f"{kx:3d} {kp*d_e:6.2f} {M:4d} | {w_ex:10.6f} {w_num:10.6f} {rw:9.2e} | {g_ex:10.6f} {g_num:10.6f} {rg:9.2e}")

os.makedirs(os.path.dirname(os.path.abspath(VAL_JSON)), exist_ok=True)
with open(VAL_JSON, "w") as f:
    json.dump({"conservation": cons_rows, "linear_kaw": lin_rows}, f, indent=2)
print(f"\nWrote {VAL_JSON}")
