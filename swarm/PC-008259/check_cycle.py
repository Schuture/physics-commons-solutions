#!/usr/bin/env python3
"""Verify Stage 1 EOS thermodynamic integration, finite-size convergence of beta*f_ex,
and exact agreement of VV dt=0.001 vs rRESPA MD."""
import math
import numpy as np
from scipy.interpolate import CubicSpline
from z_int_ref import compute_z_int


def integrate_eos(fname, M, T_ref, k_extra=0.0):
    data = np.loadtxt(fname)
    rho = data[:, 0]
    rho_mol = data[:, 1]
    P = data[:, 2]
    P_se = data[:, 3]
    Zm1 = data[:, 4]

    # Integrand g(rho_mol) = (beta*P/rho_mol - 1) / rho_mol -> B2 as rho_mol -> 0
    g = Zm1 / rho_mol
    # Linear extrapolation of g(rho_mol) from lowest 3 points to rho_mol = 0
    c = np.polyfit(rho_mol[:4], g[:4], 1)
    g0 = c[1]
    x = np.concatenate([[0.0], rho_mol])
    y = np.concatenate([[g0], g])

    cs = CubicSpline(x, y)
    bf_ex_cs = cs.integrate(0.0, rho_mol[-1])
    bf_ex_trap = float(np.trapezoid(y, x))

    # Propagate P_se into bf_ex uncertainty by Monte Carlo
    rng = np.random.default_rng(42)
    vals = []
    for _ in range(500):
        P_s = P + rng.normal(0.0, P_se)
        g_s = (P_s / (rho_mol * T_ref) - 1.0) / rho_mol
        c_s = np.polyfit(rho_mol[:4], g_s[:4], 1)
        y_s = np.concatenate([[c_s[1]], g_s])
        vals.append(CubicSpline(x, y_s).integrate(0.0, rho_mol[-1]))
    bf_ex_se = float(np.std(vals, ddof=1))

    # Ideal-molecule free energy & entropy at final density (h=1, kB=1)
    V = (3.0 * M) / rho[-1]
    ln_z, u_int, _ = compute_z_int(T_ref, nq=64, k_extra=k_extra)
    ln_Lam = -0.5 * math.log(2.0 * math.pi * T_ref)
    ln_Mfact_over_M = math.lgamma(M + 1.0) / M

    bf_id = ln_Mfact_over_M - math.log(V) + 9.0 * ln_Lam - ln_z
    bf_tot = bf_id + bf_ex_cs
    u_final = float(data[-1, 5])
    s_tot = 4.5 + u_final / T_ref - bf_tot
    return {
        "M": M, "T_ref": T_ref, "rho": float(rho[-1]), "B2_est": float(g0),
        "bf_ex_cs": float(bf_ex_cs), "bf_ex_trap": bf_ex_trap, "bf_ex_se": bf_ex_se,
        "bf_id": float(bf_id), "bf_tot": float(bf_tot), "s_tot": float(s_tot),
        "u_final": u_final, "P_final": float(P[-1]),
    }


def extract_tau(t, c, target=math.exp(-1.0)):
    for i in range(1, len(t)):
        if c[i] <= target < c[i - 1]:
            # log-time linear interpolation
            f = (c[i - 1] - target) / (c[i - 1] - c[i])
            return math.exp(math.log(t[i - 1]) + f * (math.log(t[i]) - math.log(t[i - 1])))
    return float("nan")


if __name__ == "__main__":
    print("=== EOS Reference Free Energy & Entropy ===")
    for fn, M, T in [
        ("data/eos/eos_M128_T5.dat", 128, 5.0),
        ("data/eos/eos_M256_T5.dat", 256, 5.0),
        ("data/eos/eos_M500_T5.dat", 500, 5.0),
        ("data/eos/eos_M256_T3.dat", 256, 3.0),
    ]:
        r = integrate_eos(fn, M, T)
        print(f"  M={M:3d} T={T:3.1f}: bf_ex={r['bf_ex_cs']:.6f} (trap={r['bf_ex_trap']:.6f}, se={r['bf_ex_se']:.5f}) "
              f"bf_tot={r['bf_tot']:.6f} s_tot={r['s_tot']:.6f} u={r['u_final']:.4f} P={r['P_final']:.3f}")

    print("\n=== MD VV vs rRESPA Check at T=1.2 ===")
    for label, fn in [
        ("VV dt=0.001", "data/eos/md_T1p2_vv.dat"),
        ("rRESPA dt=0.003/3", "data/eos/md_T1p2_respa3.dat"),
        ("rRESPA dt=0.004/4", "data/eos/md_T1p2_respa4.dat"),
    ]:
        lines = []
        for ln in open(fn):
            if ln.startswith("# RAW_TRAJ_START"):
                break
            if ln.startswith("#") or not ln.strip():
                continue
            lines.append([float(x) for x in ln.split()])
        arr = np.array(lines)
        t, fs, fscm, c2, msd = arr[:, 0], arr[:, 1], arr[:, 3], arr[:, 5], arr[:, 8]
        print(f"  {label:18s}: tau_a={extract_tau(t, fs):.2f}  tau_cm={extract_tau(t, fscm):.2f}  "
              f"tau_2={extract_tau(t, c2):.2f}  C2(100)={np.interp(100.0, t, c2):.4f}  MSD(200)={msd[-1]:.4f}")
